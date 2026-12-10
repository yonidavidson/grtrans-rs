use grtrans_physics::models::thickdisk::Header;

#[test]
fn thickdisk_header_fields_and_legacy_offset_match_fortran() {
    let mut rows =
        include_str!("../../../reference/fixtures/fortran/thickdisk_headers.txt").lines();
    let mut cases = 0;
    while let Some(count) = rows.next() {
        let count = count.strip_prefix('@').unwrap().parse::<usize>().unwrap();
        let mut data = Vec::new();
        for line in rows.by_ref().take(count) {
            data.extend_from_slice(line.as_bytes());
            data.extend_from_slice(b"\r\n");
        }
        data.extend_from_slice(&[0, 0xff, 0x80]);
        let mut input = data.as_slice();
        let h = Header::read(&mut input).unwrap();
        assert_eq!(input, [0, 0xff, 0x80]);
        let expected: Vec<f64> = rows
            .next()
            .unwrap()
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        let actual: Vec<_> = h
            .dims
            .map(|v| v as f64)
            .into_iter()
            .chain(h.start.map(f64::from))
            .chain(h.spacing.map(f64::from))
            .chain([h.spin])
            .chain([h.gamma, h.r0, h.rin, h.rout, h.slope, h.dt].map(f64::from))
            .chain([
                f64::from(h.coordinate_system),
                h.columns as f64,
                h.legacy_header_length as f64,
            ])
            .collect();
        assert_eq!(actual, expected);
        assert_eq!(
            [h.time, h.mass, h.charge],
            [
                [80., 1., 0.],
                [-120., 2., 0.125],
                [4., 1., 0.],
                [-2., 1., 0.],
                [0., 1., 0.]
            ][cases]
        );
        cases += 1;
    }
    assert_eq!(cases, 5);
}
