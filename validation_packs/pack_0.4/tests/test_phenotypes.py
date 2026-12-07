import numpy as np
from srvt_v3.phenotypes import fft_axial_orientation


def _line(theta,n=128):
    y,x=np.indices((n,n)); c=(n-1)/2
    # distance from line through centre with direction theta
    d=np.abs(-(x-c)*np.sin(theta)+(y-c)*np.cos(theta))
    return (d<1.5).astype(float)


def adiff(a,b):
    return abs(0.5*np.angle(np.exp(2j*(a-b))))


def test_fft_orientation_horizontal_vertical():
    ah=fft_axial_orientation(_line(0.0))
    av=fft_axial_orientation(_line(np.pi/2))
    assert adiff(ah,0.0)<0.12
    assert adiff(av,np.pi/2)<0.12
