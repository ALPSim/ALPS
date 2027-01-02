#!/usr/bin/env python3
"""An example of reading opendf output: status, G(iw, k), Sigma(iw, k) and Tr[Sigma G]."""
import sys

import h5py
import numpy as np


def read_hdf5(group):
    """Reads an object stored as data + grids. Returns (grids, data)."""
    data = group["data"][...]
    if group["data"].attrs.get("__complex__", 0):
        data = data[..., 0] + 1j * data[..., 1]
    grids = [group["grids"][str(i)]["values"][...] for i in range(len(group["grids"]))]
    return grids, data


def main(fname="output.h5"):
    with h5py.File(fname, "r") as h5file:
        data = h5file["df"]
        status = {k: v[()] for k, v in data["status"].items()}
        print("status:", status)
        if not status["ladder_valid"]:
            sys.exit("The ladder is not valid: no results to analyze.")
        if not status["converged"]:
            print("Warning: the dual fermion iterations did not converge.")

        grids, glat = read_hdf5(data["glat"])
        _, sigma_lat = read_hdf5(data["sigma_lat"])

    # Matsubara frequencies are stored as complex numbers i*w
    wgrid = grids[0][:, 1]
    kgrid = grids[1]
    beta = 2.0 * np.pi / (wgrid[1] - wgrid[0])
    nk = glat[0].size
    print("beta =", beta)
    print("Matsubara frequencies:", wgrid)
    print("k-points along one axis:", kgrid)

    # T/N sum_k Sigma(iw, k) G(iw, k) for each frequency, and its sum over the grid
    sigma_g = (sigma_lat * glat).reshape(len(wgrid), -1).sum(axis=1) / nk / beta
    print("Tr[Sigma * G] =", sigma_g.sum())
    np.savetxt("sigma_g.dat", np.column_stack([wgrid, sigma_g.real]))


if __name__ == "__main__":
    main(*sys.argv[1:2])
