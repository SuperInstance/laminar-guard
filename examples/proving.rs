use laminar_guard::Guard;
fn main() {
    println!("rho  cs   wait_x  latency_x  var_ratio_vs_rho0.3  regime");
    for rho in [0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99] {
        let g = Guard::new(rho, 1.0, 1.0);
        println!("{rho:.2} 1.0  {:7.2} {:8.2} {:10.1}  {:?}", g.wait_multiplier(), g.latency_multiplier(), g.variance_ratio_vs_baseline(), g.regime());
    }
    for cs in [0.1, 0.5, 1.0, 2.0, 4.0] {
        let g = Guard::new(0.8, 1.0, cs);
        println!("0.80 {cs:.1}  {:7.2} {:8.2} {:10.1}  {:?}", g.wait_multiplier(), g.latency_multiplier(), g.variance_ratio_vs_baseline(), g.regime());
    }
}
