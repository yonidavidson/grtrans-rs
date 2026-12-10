use grtrans_transfer::odepack::{lsoda_basic, lsoda_message, GridControls, System};

struct Decay(f64);

impl System<2> for Decay {
    fn rhs(&self, _t: f64, y: &[f64; 2]) -> [f64; 2] {
        [-self.0 * y[0] + 0.25 * y[1], -2.0 * y[1]]
    }
    fn jacobian(&self, _t: f64, _y: &[f64; 2]) -> Option<[[f64; 2]; 2]> {
        Some([[-self.0, 0.25], [0., -2.]])
    }
}

#[test]
fn native_grtrans_time_grids_compare_status_counters_and_returned_state() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/lsoda_time_grid.txt").lines();
    for line in lines.by_ref().take(9) {
        let (code, message) = line.split_once(' ').unwrap();
        assert_eq!(lsoda_message(code.parse().unwrap()), Some(message));
    }
    assert_eq!(lsoda_message(0), None);
    let mut largest = 0.0f64;
    for case in 1..=16 {
        let header: Vec<i32> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(header[0], case);
        let data: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let mut controls = GridControls {
            stop_at_grid_max: matches!(case, 3 | 5 | 7),
            ..Default::default()
        };
        match case {
            4 => {
                controls.max_steps = Some(0);
                controls.max_step = 0.015625;
            }
            5 => {
                controls.max_steps = Some(100);
                controls.max_step = 0.03125;
                controls.min_step = 1e-8;
            }
            9 => controls.max_steps = Some(1),
            10 => {
                controls.max_step = 1e-8;
                controls.min_step = 2.;
            }
            11 => {
                controls.max_steps = Some(30);
                controls.min_step = 0.25;
            }
            14 => {
                controls.max_steps = Some(30);
                controls.max_step = -0.5;
            }
            15 => {
                controls.max_steps = Some(30);
                controls.min_step = -0.5;
            }
            _ => {}
        }
        let problem = Decay(if case == 12 { 600. } else { 1.5 });
        let mut y = [1.25, -0.625];
        let mut output = [[73.; 2]; 6];
        let report = lsoda_basic(
            &problem,
            &mut y,
            &data[..6],
            &mut output,
            1e-8,
            1e-6,
            controls,
        );
        assert_eq!(report.status, header[1], "case {case}");
        assert_eq!(report.stats.map(|x| x as i32), header[2..], "case {case}");
        for (&v, &r) in y.iter().chain(output.iter().flatten()).zip(&data[6..]) {
            let error = (v - r).abs() / r.abs().max(1.);
            largest = largest.max(error);
            assert!(error < 2e-11, "case {case}: {v} vs {r}");
        }
    }
    assert!(lines.next().is_none());
    println!("Maximum scaled error {largest:e}");
}
