//! `parse_step` must reject malformed entities instead of panicking.

use occt_rs::io::parse_step;

#[test]
fn reversed_parentheses_are_an_error() {
    let text = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1 = )(;\nENDSEC;\nEND-ISO-10303-21;\n";
    assert!(parse_step(text).is_err());
}
