use grtrans_physics::models::numdisk::TemperatureTable;

fn decode_hex(hex: &str) -> Vec<u8> {
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

#[test]
fn reads_the_arrays_returned_by_the_fortran_initializer() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/numdisk_table.txt").lines();
    let (mut cases, mut values) = (0, 0);
    while let Some(case) = lines.next() {
        let hex = lines.next().unwrap();
        let bytes = decode_hex(hex);
        let mut fields = lines.next().unwrap().split_whitespace();
        let dims: [usize; 2] = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        let ts = fields.next().unwrap().parse().unwrap();
        let rs = fields.next().unwrap().parse().unwrap();
        let table = TemperatureTable::read(&bytes, ts, rs).unwrap();
        assert_eq!(table.dimensions, dims, "{case}");
        let n = dims.iter().product();
        for field in [&table.radii, &table.azimuths, &table.temperatures] {
            assert_eq!(field.len(), n);
        }
        for i in 0..n {
            let row: Vec<f32> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(
                [table.radii[i], table.azimuths[i], table.temperatures[i]],
                row.as_slice(),
                "{case} cell {i}"
            );
            values += 3;
        }
        for end in 0..bytes.len() {
            assert!(
                TemperatureTable::read(&bytes[..end], ts, rs).is_err(),
                "{case} length {end}"
            );
        }
        let mut broken = bytes;
        *broken.last_mut().unwrap() ^= 1;
        assert!(TemperatureTable::read(&broken, ts, rs).is_err());
        cases += 1;
    }
    assert_eq!((cases, values), (12, 192));
}

#[test]
fn sample_matches_native_raw_and_camera_azimuths() {
    use grtrans_physics::models::numdisk::Numdisk;
    let mut lines = include_str!("../../../reference/fixtures/fortran/numdisk_samples.txt").lines();
    let bytes = decode_hex(lines.next().unwrap());
    let disk = Numdisk::from_bytes(&bytes, 1.75, 1.).unwrap();
    let mut largest = 0_f32;
    for _ in 0..9 {
        let rows: Vec<_> = lines
            .by_ref()
            .take(8)
            .map(|l| {
                let mut fields = l.split_whitespace().skip(2);
                let values: [f32; 5] =
                    std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
                values
            })
            .collect();
        assert_eq!(rows.len(), 8);
        let points = rows.iter().map(|r| [r[1], r[2]]).collect::<Vec<_>>();
        let result = disk.sample(&points, rows[0][0]);
        for ((temperature, omega), row) in result.into_iter().zip(&rows) {
            assert_eq!(temperature, row[3], "radius {}, azimuth {}", row[1], row[2]);
            let delta = (omega - row[4]).abs();
            largest = largest.max(delta);
            assert!(
                delta < 2e-7,
                "spin {}, radius {}, omega {omega} vs {}",
                row[0],
                row[1],
                row[4]
            );
        }
    }
    assert!(lines.next().is_none());
    eprintln!("largest absolute angular velocity difference {largest:e}");
}

#[test]
fn native_disk_storage_can_be_released_and_reallocated_with_empty_axes() {
    let mut fixture =
        include_str!("../../../reference/fixtures/fortran/numdisk_storage.txt").lines();
    for k in 1..=5 {
        let header: Vec<usize> = fixture
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let [nr, nphi, rc, phc, t] = header[..] else {
            panic!("invalid table header")
        };
        let mut table = TemperatureTable::allocate(nr, nphi).unwrap();
        assert_eq!(table.dimensions, [nr, nphi]);
        assert_eq!(
            [
                table.radii.len(),
                table.azimuths.len(),
                table.temperatures.len()
            ],
            [rc, phc, t]
        );
        for i in 1..=nr * nphi {
            table.radii[i - 1] = 7. * k as f32 + i as f32 * 0.0625;
            table.azimuths[i - 1] = if i % 2 == 0 { 0.25 } else { -0.25 } * i as f32;
            table.temperatures[i - 1] = (k as f32 - i as f32) * 0.75;
            let row: Vec<f32> = fixture
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(
                row,
                [
                    table.radii[i - 1],
                    table.azimuths[i - 1],
                    table.temperatures[i - 1]
                ]
            );
        }
        drop(table);
    }
    assert!(fixture.next().is_none());
    assert!(TemperatureTable::allocate(usize::MAX, 2).is_err());
}
