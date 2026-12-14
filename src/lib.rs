//! rspice: a SPICE-style circuit simulator.
//!
//! ```
//! let deck = "RC step\nV1 in 0 PULSE(0 1 0 1n)\nR1 in out 1k\nC1 out 0 1u\n.tran 10u 5m\n.end\n";
//! let circuit = rspice::netlist::parse(deck).unwrap();
//! let result = rspice::analysis::run(&circuit).unwrap();
//! let v = result.at("v(out)", 1e-3).unwrap(); // one time constant
//! assert!((v - (1.0 - (-1.0f64).exp())).abs() < 1e-3);
//! ```

pub mod analysis;
pub mod circuit;
pub mod complex;
pub mod devices;
pub mod expr;
pub mod frontend;
pub mod generate;
pub mod linalg;
pub mod netlist;
pub mod units;
