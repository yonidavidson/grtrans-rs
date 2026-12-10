"""Generate axisymmetric KORAL snapshots with BL four-vectors and optional bins."""
import numpy as np


def write_snapshot(directory, index, binned, volume=False, *, long_format=False):
    nx, ny = 12, 20
    spin, offset, h, a, b, p = .9375, .2, .35, .04, .12, 1.25
    x1, x2 = np.meshgrid(np.linspace(np.log(2.5), np.log(200), nx),
                         (np.arange(ny) + .5) / ny, indexing="ij")
    r = offset + np.exp(x1)
    th = .5*np.pi*(1 + np.tan(h*np.pi*(-.5+x2+(1-2*x2)*(a+2**p*(b-a)/r**p))) /
                   np.tan(.5*h*np.pi))
    sigma = r**2 + spin**2*np.cos(th)**2
    sin2 = np.sin(th)**2
    gtt, gtp = -1 + 2*r/sigma, -2*spin*r*sin2/sigma
    grr = sigma / (r**2 - 2*r + spin**2)
    gpp = (r**2 + spin**2 + 2*spin**2*r*sin2/sigma)*sin2
    phase = index-40
    vr, omega = -.01*(1+.08*phase), .5*(1+.05*phase)/(r**1.5+spin)
    ut = 1/np.sqrt(-(gtt+2*gtp*omega+grr*vr**2+gpp*omega**2))
    ur, up = ut*vr, ut*omega
    br, bth, bp = 1.2*np.cos(th), 4/r, 2/r
    bt = -(grr*ur*br + (gtp*ut+gpp*up)*bp)/(gtt*ut+gtp*up)
    bins = 4
    data = np.zeros((nx,ny,42+bins if binned else 38))
    data[...,3:7] = np.stack((x1,x2,r,th),axis=-1)
    shape = (1+.3*x2)*np.exp(-r/35)*(1+.12*phase)
    data[...,9] = 1e-17*shape
    data[...,11:15] = np.stack((ut,ur,np.zeros_like(r),up),axis=-1)
    data[...,15] = sigma*np.sin(th)
    data[...,24:28] = np.stack((bt,br,bth,bp),axis=-1)*(1+.07*phase)
    data[...,32] = 6e10*(1+x2)*(1+.10*phase)
    if binned:
        data[...,42:] = shape[...,None]*np.array([5e5, 8e3, 3e2, 4.0])
    header = f"{index*20} {nx} {ny} {spin} 0 {offset} {h} {a} {b} {p}\n"
    if binned:
        header += f"{bins} 2 4096\n"
    if volume:
        # The upstream short-file layout puts azimuth outermost, polar angle innermost.
        nphi = 8
        azimuths = (np.arange(nphi)+.5)*2*np.pi/nphi - np.pi
        cube = np.zeros((nphi,nx,ny,23))
        for plane, phi in zip(cube,azimuths):
            plane[...,3:9] = np.stack((x1,x2,np.full_like(r,phi),r,th,np.full_like(r,phi)),axis=-1)
            plane[...,9] = data[...,9]*(1+.28*np.sin(phi))
            plane[...,11:15] = data[...,11:15]
            plane[...,15:19] = data[...,24:28]*(1+.15*np.cos(phi))
            plane[...,20] = data[...,32]*(1+.1*np.cos(phi))
            plane[...,21] = .06+.035*np.sin(phi)+.02*np.cos(th)
        if long_format:
            extended = np.zeros((*cube.shape[:-1], 38))
            extended[..., :15] = cube[..., :15]
            extended[..., 15] = sigma * np.sin(th)
            extended[..., 24:28] = cube[..., 15:19] * 1.1
            extended[..., 31] = cube[..., 21] * .9
            extended[..., 32] = cube[..., 20] * 1.05
            cube = extended
        data = cube
        header = f"{index*20} {nx} {ny} {nphi} {spin} 0 {offset} {h} {a} {b} {p}\n"
    (directory / "header").write_text(header)
    with (directory / f"dump{index:0{4 if volume else 3}}").open("w") as f:
        f.write(header)
        np.savetxt(f, data.reshape(-1,data.shape[-1]),fmt="%.14e")


def repack_cells(path, header_lines):
    """Write the same polar columns with packed and continued list-directed records."""
    lines = path.read_text().splitlines()
    packed = lines[:header_lines]
    cells = lines[header_lines:]
    # Four divides the 20 polar cells, so native READ ends on the same record.
    for start in range(0, len(cells), 4):
        a, b, c, d = cells[start:start + 4]
        packed.append(a + ", " + b)
        fields = c.replace("e", "D").split()
        packed.extend([", ".join(fields[:7]), " ".join(fields[7:]), d])
    path.write_text("\n".join(packed) + "\n")


def check_koral(root):
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import grtrans_python as gt

    with TemporaryDirectory() as wd:
        directory = Path(wd)
        params = dict(fhfile=str(directory/"header"), fdfile=str(directory/"dump"),
                      findf=40, gmin=-1., ftscl=1.5, fscalefac=2., nload=1,
                      standard=1, spin=.9375, mumin=.12, mumax=.12, nmu=1, phi0=-.5,
                      uout=.04, nn=[4, 4, 90], i2=16, gridvals=[6, 12, -1, 1],
                      iname="delo", mbh=4e6, nmdot=1, mdotmin=1.57e15, mdotmax=1.57e15,
                      nfreq=1, fmin=2.3e11, muval=.25)
        for binned in (False, True):
            for index in range(39, 43):
                write_snapshot(directory, index, binned)
            repack_cells(directory / "dump041", 2 if binned else 1)
            model = "KORALNTH" if binned else "KORAL"
            cases = [("BINS",1), ("HYBRIDTHBINS",1)] if binned else [("RHO",1), ("POLSYNCHTH",4)]
            for nt,fnt in [(1,1), (3,2)]:
                fixture = f"koral_{'bins' if binned else 'thermal'}_{nt}.txt"
                reference = np.loadtxt(root/"reference/fixtures/fortran"/fixture).reshape(nt,16,-1)
                offset = 0
                for mode,channels in cases:
                    _,image,_ = gt.run_image(**params,fname=model,ename=mode,nvals=channels,
                                             nt=nt,fnt=fnt,dt=20.)
                    assert image.shape == (16,channels,nt)
                    ref = reference[:,:,offset:offset+channels]
                    error = np.abs(image.transpose(2,0,1)-ref).sum(axis=1) / np.abs(ref).sum(axis=1)
                    assert np.all(error < 1e-5), (model, mode, nt, error)
                    offset += channels

        for index in range(39, 43):
            write_snapshot(directory, index, False, volume=True)
        repack_cells(directory / "dump0041", 1)
        volume_cases = [
            ("KORAL3D", "RHO", -1, 1), ("KORAL3D", "POLSYNCHTH", -1, 3),
            ("KORAL3D", "POLSYNCHTH", 4, 1),
        ]
        for model in ("KORAL3D_DISK", "KORAL3D_TOPJET", "KORAL3D_BOTJET"):
            volume_cases.extend((model, mode, -1, 1) for mode in ("RHO", "POLSYNCHTH"))
        for model, mode, gmin, frames in volume_cases:
            channels = 1 if mode == "RHO" else 4
            options = dict(params, fname=model, ename=mode, gmin=gmin, nvals=channels,
                           nt=frames, fnt=2 if frames>1 else 1, dt=20.)
            _, image, _ = gt.run_image(**options)
            filename = f"{model.lower()}_{mode.lower()}_{gmin}_{frames}.txt"
            ref = np.loadtxt(root/"reference/fixtures/fortran"/filename).reshape(frames,16,channels)
            assert image.shape == (16,channels,frames)
            scale = np.abs(ref).sum(axis=1)
            assert np.all(scale > 0)
            error = np.abs(image.transpose(2,0,1)-ref).sum(axis=1)/scale
            assert np.all(error < 1e-5), (model,mode,gmin,error)
        for index in range(39, 43):
            write_snapshot(directory, index, False, volume=True, long_format=True)
        repack_cells(directory / "dump0041", 1)
        # A native list-directed READ can continue the header on another line.
        for path in (directory / "header", directory / "dump0041"):
            first, rest = path.read_text().split("\n", 1)
            fields = first.split()
            path.write_text(", ".join(fields[:4]) + ",\n" + " ".join(fields[4:]) + "\n" + rest)
        reference = np.loadtxt(root / "reference/fixtures/fortran/koral3d_long.txt").reshape(3, 16, 9)
        for mode, gmin, ref in [("RHO", -1, reference[:, :, :1]),
                                ("POLSYNCHTH", -1, reference[:, :, 1:5]),
                                ("POLSYNCHTH", 4, reference[:, :, 5:])]:
            options = dict(params, fname="KORAL3D", ename=mode, gmin=gmin, nvals=ref.shape[-1],
                           nt=3, fnt=2, dt=20.)
            _, image, _ = gt.run_image(**options)
            error = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(axis=1)
            assert np.all(error < 1e-5), (mode, gmin, error)
        dump = directory / "dump0040"
        rows = dump.read_text().splitlines()
        rows[2] = " ".join(rows[2].split()[:23])
        dump.write_text("\n".join(rows) + "\n")
        try:
            gt.run_image(**options)
        except ValueError as error:
            assert "expected 38 columns, got 23" in str(error)
        else:
            raise AssertionError("accepted a changed cell width halfway through a KORAL3D dump")
        write_snapshot(directory, 40, True)

        opts = {**params, "fname":"KORALNTH", "ename":"BINS", "nvals":1, "fnt":1, "nt":1}
        for overrides,message in [({"nvals":4},"nvals=1"), ({"fname":"KORAL"},"KORALNTH"),
                                  ({"gmin":1.0},"stored electron temperature"),
                                  ({"spin":0.5},"spin")]:
            try:
                gt.run_image(**{**opts, **overrides})
            except ValueError as error:
                assert message in str(error)
            else:
                raise AssertionError(f"accepted {overrides}")
        path = directory/"dump040"
        lines = path.read_text().splitlines()
        lines[2] = " ".join(lines[2].split()[:-1])
        path.write_text("\n".join(lines)+"\n")
        try:
            gt.run_image(**opts)
        except ValueError as error:
            assert "expected 46 columns, got 45" in str(error)
        else:
            raise AssertionError("accepted a missing electron bin")
