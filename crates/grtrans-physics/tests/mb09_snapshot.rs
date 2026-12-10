use grtrans_physics::models::mb09::read_snapshot;

#[test]
fn reads_primitives_and_normalizes_velocity_like_fortran() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/mb09_snapshot_reader.txt").lines();
    let mut cases = 0;
    let mut undefined = 0;
    let mut largest = 0_f32;
    while let Some(case) = lines.next() {
        let hex = lines.next().unwrap();
        let bytes: Vec<_> = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        let (count, spin) = lines.next().unwrap().split_once(' ').unwrap();
        let n = count.parse::<usize>().unwrap();
        let spin = spin.trim().parse().unwrap();
        let rows = (0..n)
            .map(|_| {
                let mut fields = lines.next().unwrap().split_whitespace();
                let row: [f64; 12] =
                    std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
                assert!(fields.next().is_none());
                row
            })
            .collect::<Vec<_>>();
        let radii: Vec<_> = rows.iter().map(|v| v[0]).collect();
        let angles: Vec<_> = rows.iter().map(|v| v[1]).collect();
        let cells = read_snapshot(&bytes, &radii, &angles, spin).unwrap();
        assert_eq!(cells.len(), n);
        for (cell, row) in cells.iter().zip(rows) {
            let [vr, vt, vp] = cell.coordinate_velocity;
            let [bt, br, bth, bph] = cell.magnetic;
            let input = [cell.density, cell.pressure, vr, vt, vp, bt, br, bth, bph];
            let expected = [
                row[2], row[3], row[5], row[6], row[7], row[8], row[9], row[10], row[11],
            ];
            assert_eq!(input, expected.map(|x| x as f32), "{case}");
            let expected = row[4] as f32;
            if expected.is_nan() {
                assert!(cell.u_time.is_nan());
                undefined += 1;
            } else {
                let diff = (cell.u_time - expected).abs();
                largest = largest.max(diff);
                assert!(diff <= 2.4e-7, "{case}: {} vs {expected}", cell.u_time);
            }
        }
        for end in 0..bytes.len() {
            assert!(
                read_snapshot(&bytes[..end], &radii, &angles, spin).is_err(),
                "{case} length {end}"
            );
        }
        assert!(read_snapshot(&bytes, &radii[1..], &angles, spin).is_err());
        assert!(read_snapshot(&bytes, &radii[1..], &angles[1..], spin).is_err());
        cases += 1;
    }
    eprintln!("largest absolute u^t difference {largest:e}");
    assert_eq!((cases, undefined), (8, 8));
}
