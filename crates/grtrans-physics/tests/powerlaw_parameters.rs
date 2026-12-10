//! Both Fortran emission modules use default REAL in the parameter object.
use grtrans_physics::Emis;

#[test]
fn powerlaw_cutoffs_and_slopes_match_native_parameter_assignment() {
    let values: Vec<Vec<f64>> =
        include_str!("../../../reference/fixtures/fortran/powerlaw_parameters.txt")
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect()
            })
            .collect();
    let (profiles, remainder) = values.as_chunks::<7>();
    assert!(remainder.is_empty());
    assert_eq!(profiles.len(), 6);
    for profile in profiles {
        let first = &profile[0];
        let name = if first[0] == 1. {
            "POLSYNCHPL"
        } else {
            "SYNCHPL"
        };
        let mut emis = Emis::select(name);
        emis.npts = profile.len();
        let gmin: Vec<_> = profile.iter().map(|row| row[2]).collect();
        emis.set_synchpl_model(first[1], &gmin, first[3]);
        for (i, row) in profile.iter().enumerate() {
            assert_eq!([emis.p[i], emis.gmin[i], emis.gmax], row[4..]);
        }
    }
}
