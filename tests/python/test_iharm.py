"""Generate exported IHARM binary snapshots in modified Kerr-Schild coordinates."""
import numpy as np


def write_iharm(directory, index, mmks, heated):
    nx, ny, nz = 12, 16, 32
    spin, slope, gamma = .9375, .45, 4/3
    smooth, xt, power = .5, .82, 6.
    start = np.log(1.8)
    x,y,phi = np.meshgrid(np.linspace(start,np.log(250),nx),
                          (np.arange(ny)+.5)/ny,(np.arange(nz)+.5)*2*np.pi/nz,indexing="ij")
    def theta(x,y):
        geo = np.pi*y + .5*(1-slope)*np.sin(2*np.pi*y)
        if not mmks:
            return geo
        z = 2*y-1
        coeff = np.pi/(2+2/(xt**power*(power+1)))
        jet = coeff*z*(1+(z/xt)**power/(power+1)) + np.pi/2
        return geo + np.exp(-smooth*(x-start))*(jet-geo)
    r = np.exp(x)
    th = theta(x,y)
    dt_dx = (theta(x+1e-5,y)-theta(x-1e-5,y))/2e-5
    dt_dy = (theta(x,y+1e-5)-theta(x,y-1e-5))/2e-5
    delta = r*r-2*r+spin*spin
    sigma = r*r+spin*spin*np.cos(th)**2
    sin2 = np.sin(th)**2
    gtt,gtp = -1+2*r/sigma, -2*spin*r*sin2/sigma
    grr = sigma/delta
    gpp = (r*r+spin*spin+2*spin*spin*r*sin2/sigma)*sin2
    phase = index-40
    omega = .8*(1+.015*phase)/(r**1.5+spin)
    vr = -.006*(1+.1*phase)
    ut = 1/np.sqrt(-(gtt+2*gtp*omega+grr*vr**2+gpp*omega**2))
    ur, up = ut*vr, ut*omega
    br,bt,bp = .2*np.cos(th), .4/r, .8/r
    b0 = -(grr*ur*br+(gtp*ut+gpp*up)*bp)/(gtt*ut+gtp*up)
    def to_modified(t,rad,pol,az):
        return np.stack((t+2*r/delta*rad,rad/r,(pol-dt_dx*rad/r)/dt_dy,
                         az+spin/delta*rad),axis=-1)
    data = np.zeros((nx,ny,nz,13+int(heated)),dtype="<f4")
    data[...,:3] = np.stack((x,y,phi),axis=-1)
    data[...,3] = (1+.3*np.cos(phi))*np.exp(-r/65)*(1+.11*phase)
    data[...,4] = .03*data[...,3]*(1+.2*y)
    data[...,5:9] = to_modified(ut,ur,0.,up)
    data[...,9:13] = to_modified(b0,br,bt,bp)*(1+.12*phase)
    if heated:
        data[...,13] = .02*(1+.3*y+.1*phase)
    head = [20*index,nx,ny,nz,spin,slope,gamma,smooth,xt,power,start,int(mmks),
            int(heated),0,8+int(heated),r.min(),r.max()]
    (directory/"header").write_text(" ".join(map(str,head))+"\n")
    data.tofile(directory/f"dump{index:03}.bin")


def check_iharm(root):
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import grtrans_python as gt

    with TemporaryDirectory() as wd:
        directory = Path(wd)
        options = dict(fname="IHARM", fdfile=str(directory/"dump"), fhfile=str(directory/"header"),
                       findf=40, nload=1, standard=1, spin=.9375, mumin=.12, mumax=.12, nmu=1,
                       phi0=-.5, uout=.04, nn=[4,4,90], i2=16, gridvals=[6,12,-1,1],
                       iname="delo", mbh=4e6, nmdot=1, mdotmin=1e20, mdotmax=1e20,
                       nfreq=1, fmin=2.3e11, muval=.25)
        for mmks, heated in [(False,False),(True,True)]:
            for i in range(39,43):
                write_iharm(directory,i,mmks,heated)
            cases = [("RHO",1,1,1),("POLSYNCHTH",4,4,1)]
            if heated:
                cases.append(("POLSYNCHTH",4,-1,3))
            for mode,channels,gmin,frames in cases:
                _, image, _ = gt.run_image(**options,ename=mode,nvals=channels,gmin=gmin,
                                           nt=frames,fnt=2 if frames>1 else 1,dt=20.)
                path = root/"reference/fixtures/fortran"/f"iharm_{int(mmks)}_{mode.lower()}_{gmin}.txt"
                ref = np.loadtxt(path).reshape(frames,16,channels)
                assert image.shape == (16,channels,frames)
                error=np.abs(image.transpose(2,0,1)-ref).sum(axis=1)/np.abs(ref).sum(axis=1)
                assert np.all(error < 5e-6), (mmks,mode,gmin,error)
            if not heated:
                try:
                    gt.run_image(**options,ename="POLSYNCHTH",nvals=4,gmin=-1.)
                except ValueError as err:
                    assert "electron entropy" in str(err)
                else:
                    raise AssertionError("accepted an absent IHARM electron entropy column")
        with (directory/"dump040.bin").open("r+b") as stream:
            stream.truncate(64)
        try:
            gt.run_image(**options,ename="RHO",nvals=1)
        except ValueError as err:
            assert "bytes" in str(err)
        else:
            raise AssertionError("accepted a truncated IHARM dump")
