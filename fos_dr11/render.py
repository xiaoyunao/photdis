"""Render one Galactic Aitoff and two Galactic polar orthographic views of one RGB sky."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib import patheffects
from matplotlib.projections.geo import AitoffAxes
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


def close_patch(patch):
    return np.stack([diameter_closing(channel, diameter_threshold=10, connectivity=2)
                     for channel in patch.transpose(2,0,1)],axis=2)


def close_channels(image):
    # A component changed by diameter closing spans fewer than 10 pixels.
    # A 10-pixel halo therefore makes each tile interior identical to a
    # full-image closing, while keeping the component trees small.
    ny,nx = image.shape[:2]
    result = np.empty_like(image)
    tiles = [(y,x,min(y+384,ny),min(x+384,nx)) for y in range(0,ny,384) for x in range(0,nx,384)]
    def patch(tile):
        y,x,b,r = tile
        return image[max(0,y-10):b+10,max(0,x-10):r+10]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for (y,x,b,r),closed in zip(tiles,pool.map(close_patch,map(patch,tiles))):
            dy,dx = min(y,10),min(x,10)
            result[y:b,x:r] = closed[dy:dy+b-y,dx:dx+r-x]
    return result


def project(view, rgb, support, size=2001):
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
    image = close_channels(image)
    image[~covered] = 255
    return image, int(covered.sum())


INK = "#273039"
GRID = dict(color="#929ca5", linewidth=.52, linestyle=(0,(2,4)), alpha=.72, zorder=2)
LETTER = [patheffects.withStroke(linewidth=1.8, foreground="white", alpha=.88)]


def aitoff_xy(lon, lat):
    lon,lat = np.broadcast_arrays(lon,lat)
    xy = AitoffAxes.AitoffTransform(1).transform(np.deg2rad(np.stack((-lon,lat),axis=-1)))
    return xy.T * np.array([[4/np.pi],[2/np.pi]])


def aitoff_axes(ax):
    lat = np.linspace(-90,90,361)
    for l in (-120,-60,0,60,120):
        ax.plot(*aitoff_xy(l,lat), **GRID)
        x,y = aitoff_xy([l],[0])[:,0]
        ax.annotate(f"{l%360}°",(x,y),xytext=(0,4),textcoords="offset points",
                    ha="center",va="bottom",fontsize=11,color=INK,path_effects=LETTER)
    lon = np.linspace(-180,180,721)
    for b in (-60,-30,0,30,60):
        ax.plot(*aitoff_xy(lon,b), **GRID)
        x,y = aitoff_xy([180],[b])[:,0]
        ax.annotate(f"{b:+d}°" if b else "0°",(x,y),xytext=(-5,0),textcoords="offset points",
                    ha="right",va="center",fontsize=11,color=INK,annotation_clip=False)
    for y,label,offset in [(1,"N",4),(-1,"S",-4)]:
        ax.annotate(label,(0,y),xytext=(0,offset),textcoords="offset points",
                    ha="center",va="bottom" if y>0 else "top",fontsize=12,weight="bold",color=INK)
    ax.set_xlabel("Galactic longitude, ℓ", labelpad=20,fontsize=13)
    ax.set_ylabel("Galactic latitude, b", labelpad=22,fontsize=13)


def polar_axes(ax, north):
    sign = 1 if north else -1
    # Latitude on an orthographic polar disk has radius cos(b).
    theta = np.linspace(0,2*np.pi,721)
    for b in (30,60):
        rad = np.cos(np.deg2rad(b))
        ax.plot(rad*np.sin(theta),rad*np.cos(theta),**GRID)
        ax.text(rad*.7071,rad*.7071,f"b = {sign*b:+d}°",ha="center",va="center",
                fontsize=10.5,color=INK,path_effects=LETTER)
    for l in (0,90,180,270):
        a = np.deg2rad(l)
        x,y = -np.sin(a),-sign*np.cos(a)
        ax.plot([0,x],[0,y],**GRID)
        label = f"ℓ = {l}°" if l==0 else f"{l}°"
        ax.annotate(label,(x,y),xytext=(6*x,6*y),textcoords="offset points",
                    ha="right" if x<-.5 else "left" if x>.5 else "center",
                    va="bottom" if y>.5 else "top" if y<-.5 else "center",
                    fontsize=11,color=INK,annotation_clip=False)
    ax.figure.text(.5,.969,"N" if north else "S",ha="center",va="center",
                   fontsize=18,fontweight="semibold",color=INK)
    ax.set_xlabel("Galactic equator at rim  (b = 0°)", labelpad=22,fontsize=12)


def draw(view, image, dest):
    full = view == "aitoff"
    fig = plt.figure(figsize=(10.3,5.65) if full else (6.6,6.65),facecolor="white")
    ax = fig.add_axes([.084,.145,.902,.802] if full else [.09,.105,.82,.795])
    extent = (-2,2,-1,1) if full else (-1,1,-1,1)
    ax.imshow(image,origin="lower",extent=extent,interpolation="none")
    ax.add_patch(Ellipse((0,0),4 if full else 2,2,fill=False,edgecolor="#858a8f",linewidth=.5))
    ax.set_xlim(*extent[:2])
    ax.set_ylim(-1,1)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    if full:
        aitoff_axes(ax)
    else:
        polar_axes(ax,view=="north")
    for ext in ("png","pdf"):
        fig.savefig(dest/f"{view}.{ext}",dpi=600,facecolor="white")
    plt.close(fig)


def validate_geometry():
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
