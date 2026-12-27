# laminar-guard

Queueing-correct latency-turbulence early warning. Zero dependencies, MIT.

Born from a 2026-12-27 audit of SuperInstance Paper 06 (laminar vs turbulent
systems). The paper's Software Reynolds Number `SRN = lambda*E[r]*C/sigma_tau`
has capacity and service-variability signs backwards, and its headline
numbers (92x variance, 94.3% prediction) do not survive reproduction:
SRN-threshold prediction scored 83.3% held-out vs an 85.0% majority baseline
in our simulation, while the Kingman form in this crate scored 96.3%
(synthetic episodes; see audit). The phenomenon is real — tail latency
diverges as utilization -> 1, amplified by variability — Kingman's formula
is the correct guard:

`E[wait] ~= rho/(1-rho) * (ca^2 + cs^2)/2 * E[service]`

```rust
use laminar_guard::{Guard, Regime};
let g = Guard::from_rates(80.0, 1.0, 100.0, 1.0); // lambda, mu/server, servers, service CV
assert_eq!(g.regime(), Regime::Transition);
```

Measured M/G/1 (Thor, seeded): rho 0.3->0.95 variance ratio 148.7x;
rho 0.3->0.99 ratio 725.6x — variance ratios are endpoint-dependent, there
is no universal constant. Full audit: SuperInstance/synergy-brainstorming
`NOTES/2026-12-27-papers-audit-p01-p06.md`.
