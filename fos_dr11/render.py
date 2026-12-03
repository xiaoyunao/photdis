"""Render one Galactic Aitoff and two Galactic polar orthographic views of one RGB sky."""
import argparse
import hashlib
import json
from pathlib import Path

import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
from skimage.morphology import diameter_closing

HERE = Path(__file__).resolve().parent
VIEWS = ("aitoff", "north", "south")


def sky(view, x, y):
    """Inverse projection on the unit disk. The Aitoff disk is displayed at 2:1."""
    radius = np.hypot(x, y)
    if view == "aitoff":
        alpha = radius * np.pi/2
        sinc = np.sinc(alpha/np.pi)
        lat = np.arcsin(np.clip(y*np.pi/2*sinc, -1, 1))
        lon = -2*np.arctan2(x*np.pi/2*sinc, np.cos(alpha))
        return hp.Rotator(coord=["G","C"])(np.rad2deg(lon), np.rad2deg(lat), lonlat=True)
    sign = 1 if view == "north" else -1
    lon = np.rad2deg(np.arctan2(-x, -sign*y)) % 360
    lat = sign*np.rad2deg(np.arccos(np.clip(radius,0,1)))
    return hp.Rotator(coord=["G","C"])(lon, lat, lonlat=True)


def project(view, rgb, support, size=1201):
    nx = size*2-1 if view == "aitoff" else size
    x,y = np.meshgrid(np.linspace(-1,1,nx), np.linspace(-1,1,size))
    disk = x*x+y*y <= 1.
    ra,dec = sky(view,x[disk],y[disk])
    pix = hp.ang2pix(hp.npix2nside(len(support)), ra, dec, lonlat=True)
    covered = np.zeros_like(disk)
    covered[disk] = support[pix]
    image = np.zeros((*disk.shape,3),"u1")
    image[disk] = rgb[pix]
    # The reference closes each projected channel independently. Restore the
    # original observed-sky mask so small gaps also remain blank.
    for c in range(3):
        image[...,c] = diameter_closing(image[...,c], diameter_threshold=10, connectivity=2)
    image[~covered] = 255
    return image, int(covered.sum())


def draw(view, image, dest):
    full = view == "aitoff"
    width = 10 if full else 6
    height = width/2 if full else width
    fig = plt.figure(figsize=(width, height), facecolor="white")
    ax = fig.add_axes([.006,.006,.988,.988])
    extent = (-2,2,-1,1) if full else (-1,1,-1,1)
    ax.imshow(image, origin="lower", extent=extent, interpolation="none")
    ax.add_patch(Ellipse((0,0),4 if full else 2,2,fill=False,edgecolor="#909396",linewidth=.45))
    ax.set_xlim(*extent[:2])
    ax.set_ylim(-1,1)
    ax.set_axis_off()
    for ext in ("png","pdf"):
        fig.savefig(dest/f"{view}.{ext}",dpi=300,facecolor="white")
    plt.close(fig)


def validate_geometry():
    from matplotlib.projections.geo import AitoffAxes
    lon = np.array([0.,45.,120.,-179.,179.])
    lat = np.array([0.,30.,-80.,45.,-45.])
    xy = AitoffAxes.AitoffTransform(1).transform(np.deg2rad(np.stack((-lon,lat),axis=1)))
    ra,dec = sky("aitoff",*(xy.T/(np.pi/2)))
    gl,gb = hp.Rotator(coord=["C","G"])(ra,dec,lonlat=True)
    np.testing.assert_allclose((gl-lon+180)%360-180, 0, atol=1.e-8)
    np.testing.assert_allclose(gb,lat,atol=1.e-8)
    for view,s in [("north",1),("south",-1)]:
        a = np.array([0.,90.,180.,270.])
        d = s*np.array([0.,30.,45.,65.])
        px,py = hp.projector.OrthographicProj(rot=[0,s*90,0],half_sky=True).ang2xy(a,d,lonlat=True)
        ra,dec = sky(view,px,py)
        gl,gb = hp.Rotator(coord=["C","G"])(ra,dec,lonlat=True)
        np.testing.assert_allclose((gl-a+180)%360-180,0,atol=1.e-7)
        np.testing.assert_allclose(gb,d,atol=1.e-6)
        # Independently check the ICRS positions of the IAU Galactic poles.
        ra0,dec0 = sky(view,np.array([0.]),np.array([0.]))
        np.testing.assert_allclose(np.asarray(ra0)%360, 192.85948 if s==1 else 12.85948, atol=2.e-4, rtol=0)
        np.testing.assert_allclose(dec0,s*27.12825,atol=2.e-4,rtol=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    args = parser.parse_args()
    validate_geometry()
    with np.load(args.map) as t:
        rgb,support=t["rgb"],t["support"]
    assert rgb.shape == (hp.nside2npix(512),3) and support.dtype == np.bool_
    log = dict(display_map_sha256=hashlib.sha256(args.map.read_bytes()).hexdigest(),projections={})
    args.out.mkdir(parents=True,exist_ok=True)
    for view in VIEWS:
        image,n = project(view,rgb,support)
        assert n > 0
        draw(view,image,args.out)
        log["projections"][view] = dict(frame="Galactic", projection="Aitoff" if view=="aitoff" else "orthographic",
            center_b_deg={"north":90,"south":-90,"aitoff":0}[view], rendered_observed_pixels=n,shape=list(image.shape),
            sha256={ext:hashlib.sha256((args.out/f"{view}.{ext}").read_bytes()).hexdigest() for ext in ("pdf","png")})
    (args.out/"figures.json").write_text(json.dumps(log,indent=2)+"\n")


if __name__ == "__main__":
    main()
