#![cfg(not(feature = "check_order"))]
use doubled::*;

/// These panicked in debug builds
#[test]
fn unordered_operands() {
    let r = Doubled::from(1_f32).add_checked(2.);
    assert_eq!((r.0, r.1), (3., 0.));
    let r = 0_f32.add_checked(Doubled::from(1_f32));
    assert_eq!((r.0, r.1), (1., 0.));
    let r = Doubled::from(1_f64).add_checked(2.);
    assert_eq!((r.0, r.1), (3., 0.));
    let r = Doubled::from(1_f64).sub_checked(Doubled::from(3_f64));
    assert_eq!((r.0, r.1), (-2., 0.));
}
