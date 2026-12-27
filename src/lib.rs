//! Latency "turbulence" early warning, queueing-correct.
//!
//! Born from an audit of SuperInstance Paper 06 (laminar vs turbulent
//! systems). The paper's Software Reynolds Number,
//! `SRN = lambda * E[r] * C / sigma_tau`, has two signs backwards:
//! more capacity `C` raises SRN (predicting more turbulence) and more
//! service-time variability `sigma_tau` lowers it (predicting calmer
//! flow). Measured on an M/G/1 queue at fixed utilization 0.8, raising
//! service CV from 0.1 to 4.0 raised latency variance 5.4 -> 2913
//! (540x) while SRN fell 40x. An SRN-threshold predictor scored 83.3%
//! held-out, below the 85.0% majority-class baseline.
//!
//! What survives is the phenomenon: tail latency diverges smoothly as
//! utilization approaches 1, amplified by variability. Kingman's
//! heavy-traffic formula captures both signs:
//!
//! ```text
//! E\[wait\] ~= rho/(1-rho) * (ca^2 + cs^2)/2 * E\[service\]
//! ```
//!
//! This crate is that formula as a guard: feed it arrival/service
//! statistics, get a regime and a predicted wait multiplier. Zero deps.
//!
//! ```
//! use laminar_guard::{Guard, Regime};
//! let g = Guard::new(0.95, 1.0, 2.0); // rho, arrival CV, service CV
//! assert_eq!(g.regime(), Regime::Turbulent);
//! assert!(g.wait_multiplier() > 40.0);
//! ```

/// Flow regime from predicted wait multiplier.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regime {
    /// Wait multiplier < 2: latency close to service time.
    Laminar,
    /// 2..=10: tail growing, shed or scale soon.
    Transition,
    /// > 10 (or rho >= 1): tail-dominated; act now.
    Turbulent,
}

/// Kingman guard over one queue / service stage.
#[derive(Debug, Clone, Copy)]
pub struct Guard {
    /// Utilization rho = lambda / (C * mu), in [0, inf).
    pub rho: f64,
    /// Coefficient of variation of inter-arrival times (1 = Poisson).
    pub ca: f64,
    /// Coefficient of variation of service times.
    pub cs: f64,
}

impl Guard {
    pub fn new(rho: f64, ca: f64, cs: f64) -> Self {
        Self { rho: rho.max(0.0), ca: ca.max(0.0), cs: cs.max(0.0) }
    }

    /// Build from rates: arrival rate, per-server service rate, servers,
    /// service CV. Capacity enters correctly: more servers, lower rho.
    pub fn from_rates(lambda: f64, mu_per_server: f64, servers: f64, cs: f64) -> Self {
        let rho = if mu_per_server > 0.0 && servers > 0.0 {
            lambda / (servers * mu_per_server)
        } else { f64::INFINITY };
        Self::new(rho, 1.0, cs)
    }

    /// Kingman E\[wait\] / E\[service\]. `INFINITY` at rho >= 1 (unstable:
    /// queue grows without bound, no steady-state latency exists).
    pub fn wait_multiplier(&self) -> f64 {
        if self.rho >= 1.0 { return f64::INFINITY; }
        self.rho / (1.0 - self.rho) * (self.ca * self.ca + self.cs * self.cs) / 2.0
    }

    /// Predicted mean latency / mean service time = 1 + wait multiplier.
    pub fn latency_multiplier(&self) -> f64 { 1.0 + self.wait_multiplier() }

    /// Variance scale relative to rho=0.3, CV=1 baseline, ~((1+cs^2)/(1-rho))^2
    /// normalized. Use for "how many x baseline variance" alarms; the
    /// ratio is endpoint-dependent, so always state the baseline.
    pub fn variance_ratio_vs_baseline(&self) -> f64 {
        if self.rho >= 1.0 { return f64::INFINITY; }
        let cur = (1.0 + self.cs * self.cs) / (1.0 - self.rho);
        let base = 2.0 / 0.7;
        (cur / base) * (cur / base)
    }

    pub fn regime(&self) -> Regime {
        let w = self.wait_multiplier();
        if w < 2.0 { Regime::Laminar }
        else if w <= 10.0 { Regime::Transition }
        else { Regime::Turbulent }
    }

    /// Servers needed to bring rho to `target_rho` at the same load.
    pub fn servers_for(&self, current_servers: f64, target_rho: f64) -> f64 {
        if target_rho <= 0.0 { return f64::INFINITY; }
        (current_servers * self.rho / target_rho).ceil()
    }
}

/// Streaming estimator: EWMA of utilization and service CV from samples.
/// Feed (busy_fraction, service_time) per window; read `guard()`.
#[derive(Debug, Clone)]
pub struct Estimator {
    alpha: f64,
    rho: f64,
    mean_svc: f64,
    var_svc: f64,
    n: u64,
}

impl Estimator {
    pub fn new(alpha: f64) -> Self {
        Self { alpha: alpha.clamp(0.001, 1.0), rho: 0.0, mean_svc: 0.0, var_svc: 0.0, n: 0 }
    }
    pub fn observe(&mut self, busy_fraction: f64, service_time: f64) {
        let a = if self.n == 0 { 1.0 } else { self.alpha };
        self.rho += a * (busy_fraction.clamp(0.0, 1.0) - self.rho);
        let d = service_time - self.mean_svc;
        self.mean_svc += a * d;
        self.var_svc += a * (d * (service_time - self.mean_svc) - self.var_svc);
        self.n += 1;
    }
    pub fn guard(&self) -> Guard {
        let cs = if self.mean_svc > 0.0 {
            (self.var_svc.max(0.0)).sqrt() / self.mean_svc
        } else { 0.0 };
        Guard::new(self.rho, 1.0, cs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn capacity_calms() {
        // Paper SRN rises with C; reality: rho falls.
        let few = Guard::from_rates(80.0, 1.0, 100.0, 1.0);
        let many = Guard::from_rates(80.0, 1.0, 200.0, 1.0);
        assert!(many.wait_multiplier() < few.wait_multiplier() / 5.0);
    }
    #[test] fn variability_turbulates() {
        // Paper SRN falls with sigma; reality: wait grows with cs^2.
        let calm = Guard::new(0.8, 1.0, 0.1);
        let wild = Guard::new(0.8, 1.0, 4.0);
        assert!(wild.wait_multiplier() > calm.wait_multiplier() * 10.0);
        assert_eq!(wild.regime(), Regime::Turbulent);
    }
    #[test] fn regimes_and_instability() {
        assert_eq!(Guard::new(0.3, 1.0, 1.0).regime(), Regime::Laminar);
        assert_eq!(Guard::new(0.85, 1.0, 1.0).regime(), Regime::Transition);
        assert_eq!(Guard::new(0.99, 1.0, 1.0).regime(), Regime::Turbulent);
        assert!(Guard::new(1.0, 1.0, 1.0).wait_multiplier().is_infinite());
    }
    #[test] fn variance_ratio_endpoints() {
        // rho .3->.95 (CV=1): measured M/G/1 var ratio 148.7x; model ~196x.
        // Order-of-magnitude, endpoint-dependent: no universal "92x".
        let r = Guard::new(0.95, 1.0, 1.0).variance_ratio_vs_baseline();
        assert!(r > 100.0 && r < 400.0, "{r}");
    }
    #[test] fn estimator_tracks() {
        let mut e = Estimator::new(0.2);
        for i in 0..500 { e.observe(0.9, if i % 2 == 0 { 0.5 } else { 1.5 }); }
        let g = e.guard();
        assert!((g.rho - 0.9).abs() < 0.05);
        assert!((g.cs - 0.5).abs() < 0.15, "cs={}", g.cs);
    }
    #[test] fn servers_for_target() {
        let g = Guard::from_rates(95.0, 1.0, 100.0, 1.0);
        assert_eq!(g.servers_for(100.0, 0.7), 136.0);
    }
}
