use grtrans_transfer::odepack::controls::{
    dumach, dumsum, iumach, MessageControls,
    MessageParameter::{OutputUnit, PrintFlag},
};

#[test]
fn native_roundoff_saved_controls_and_fatal_reports() {
    let mut controls = MessageControls::default();
    let mut counts = [0; 4];
    for line in include_str!("../../../reference/fixtures/fortran/odepack_controls.txt").lines() {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap();
        let bits = |v: &str| u64::from_str_radix(v, 16).unwrap();
        let num = |v: &str| v.parse::<i32>().unwrap();
        match kind {
            "defaults" => {
                assert_eq!(dumach().to_bits(), bits(fields.next().unwrap()));
                assert_eq!(iumach(), num(fields.next().unwrap()));
                assert_eq!(
                    controls.ixsav(OutputUnit, None),
                    num(fields.next().unwrap())
                );
                assert_eq!(controls.ixsav(PrintFlag, None), num(fields.next().unwrap()));
                counts[0] += 1;
            }
            "sum" => {
                let a = f64::from_bits(bits(fields.next().unwrap()));
                let b = f64::from_bits(bits(fields.next().unwrap()));
                assert_eq!(dumsum(a, b).to_bits(), bits(fields.next().unwrap()));
                counts[1] += 1;
            }
            "report" => {
                let level = num(fields.next().unwrap());
                let mut probe = MessageControls::default();
                probe.xsetf(num(fields.next().unwrap()));
                probe.xsetun(37);
                let returned = probe.xerrwd(level).is_continue();
                assert_eq!(1 + i32::from(returned), num(fields.next().unwrap()));
                assert_eq!(
                    num(fields.next().unwrap()),
                    0,
                    "Fortran wrote diagnostic bytes"
                );
                counts[3] += 1;
            }
            _ => {
                let value = num(fields.next().unwrap());
                match kind {
                    "unit" => controls.xsetun(value),
                    "flag" => controls.xsetf(value),
                    "raw-unit" | "raw-flag" => {
                        let parameter = if kind == "raw-unit" {
                            OutputUnit
                        } else {
                            PrintFlag
                        };
                        assert_eq!(
                            controls.ixsav(parameter, Some(value)),
                            num(fields.next().unwrap())
                        );
                    }
                    other => panic!("unexpected fixture case {other}"),
                }
                assert_eq!(
                    controls.ixsav(OutputUnit, None),
                    num(fields.next().unwrap())
                );
                assert_eq!(controls.ixsav(PrintFlag, None), num(fields.next().unwrap()));
                counts[2] += 1;
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(counts, [1, 18, 36, 10]);
}
