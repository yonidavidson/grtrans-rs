use grtrans_physics::models::iharm::Header;
use std::io::Cursor;

fn values(line: &str, name: &str) -> Vec<f64> {
    let mut words = line.split_whitespace();
    assert_eq!(words.next(), Some(name));
    words.map(|s| s.parse().unwrap()).collect()
}

#[test]
fn iharm_header_and_standalone_grid_match_fortran() {
    let native = include_str!("../../../reference/fixtures/fortran/iharm_grid.txt");
    let mut worst = 0_f64;
    for case in native.split("case ").skip(1) {
        let mut lines = case.lines();
        let mode = lines.next().unwrap();
        let mut deck = String::new();
        for _ in 0..2 {
            deck.push_str(lines.next().unwrap().strip_prefix("deck ").unwrap());
            deck.push('\n');
        }
        let h = Header::read(&mut Cursor::new(deck)).unwrap();
        let header = [
            h.time,
            h.size[0] as f64,
            h.size[1] as f64,
            h.size[2] as f64,
            h.spin.into(),
            h.slope,
            h.gamma,
            h.smooth,
            h.xt,
            h.power,
            h.start,
            u8::from(h.mmks).into(),
            u8::from(h.electrons).into(),
            u8::from(h.radiation_units.is_some()).into(),
            h.primitive_count.into(),
            h.radius_bounds[0],
            h.radius_bounds[1],
        ];
        assert_eq!(header.as_slice(), values(lines.next().unwrap(), "header"));
        if mode == "1" {
            assert_eq!(
                h.radiation_units.unwrap().as_slice(),
                values(lines.next().unwrap(), "units")
            );
        }
        let grid = values(lines.next().unwrap(), "grid");
        let cells = h
            .uniform_grid([grid[0], grid[1]], [grid[2], grid[3], grid[4]])
            .unwrap();
        for point in cells {
            let want = values(lines.next().unwrap(), "point");
            let [x1, x2, x3] = point.coordinates;
            for (actual, reference) in [x1, x2, x3, point.radius, point.theta, point.phi]
                .into_iter()
                .zip(want)
            {
                let err = (f64::from(actual) - reference).abs() / reference.abs().max(1.);
                assert!(err < 3e-7, "{mode}: {actual} vs {reference}");
                worst = worst.max(err);
            }
        }
        assert!(lines.next().is_none());
    }
    eprintln!("IHARM grid maximum scaled error: {worst:e}");
}

#[test]
fn absent_radiation_scales_and_undefined_grid_dimensions_are_rejected() {
    for bad in [
        "0 2 3 4 0 .3 1.3 .5 .8 6 0 1 1 1 9 2 90 /",
        "0,2,,4,0,.3,1.3,.5,.8,6,0,0,0,0,8,2,90 /",
    ] {
        assert!(Header::read(&mut Cursor::new(bad)).is_err());
    }
}

#[test]
fn standalone_grid_workspace_extents_and_values_match_fortran() {
    use grtrans_physics::models::iharm::GridWorkspace;

    let mut lines =
        include_str!("../../../reference/fixtures/fortran/iharm_grid_storage.txt").lines();
    for (determinants, tensors) in [(0, 0), (4, 4), (7, 2), (2, 5)] {
        let shape: Vec<usize> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let mut grid = GridWorkspace::new(determinants, tensors).unwrap();
        assert_eq!(
            [
                grid.determinant.len(),
                10,
                grid.metric_cov.len(),
                10,
                grid.metric_con.len(),
                16,
                grid.drdx.len()
            ],
            shape.as_slice()
        );
        for (i, det) in grid.determinant.iter_mut().enumerate() {
            *det = (i + 1) as f32 / 8.;
        }
        for i in 0..tensors {
            let cell = (i + 1) as f32;
            grid.metric_cov[i] = std::array::from_fn(|j| 32. * cell + (j + 1) as f32);
            grid.metric_con[i] = std::array::from_fn(|j| -16. * cell - (j + 1) as f32 / 2.);
            grid.drdx[i] = std::array::from_fn(|j| 64. * cell + (j + 1) as f32 / 4.);
        }
        let expected: Vec<f32> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(
            [
                grid.determinant.iter().sum::<f32>(),
                grid.metric_cov.iter().flatten().sum(),
                grid.metric_con.iter().flatten().sum(),
                grid.drdx.iter().flatten().sum()
            ],
            expected.as_slice()
        );
    }
    assert!(lines.next().is_none());
    assert!(GridWorkspace::new(1, usize::MAX).is_err());
}
