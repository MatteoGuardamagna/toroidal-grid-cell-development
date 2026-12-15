#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
topology_recovery.py
====================

Ground-truth recovery test for the grid-cell persistent-cohomology pipeline.

Simulates a population of spiking neurons whose latent variable is a torus
T^2 = S1 x S1, then runs the *exact* analysis pipeline from Gardner et al.
2022 (Nature, "Toroidal topology of population activity in grid cells") on the
simulated spikes. If the pipeline is sound, the barcode should show

    b0 = 1,  b1 = 2,  b2 = 1

and the two most persistent H1 cocycles should decode back to the two
ground-truth grid phases.

--------------------------------------------------------------------------
ANALYSIS CODE PROVENANCE
--------------------------------------------------------------------------
PART 2 is the pipeline from `pups_tda_analysis.py`, with the helpers it calls
lifted out of `tda_utils.py`:

    pca, radial_downsampling, sample_denoising1, from_giotto_to_ripser,
    get_coords_consistent, reduce_circular_coordinates, LLL, GS, proj,
    gs_cofficient, smooth_knn_dist, compute_membership_strengths

Only those are copied across, so this module needs nothing beyond numpy,
scipy, scikit-learn, matplotlib and ripser -- not dreimac, kneed, shapely,
skimage, statsmodels or giotto-tda, all of which `import tda_utils` pulls in.
`smooth_knn_dist` and `compute_membership_strengths` originate in the UMAP
library (McInnes et al.), as the original source notes.

Modifications, all flagged `# [mod]`:
  * numba made optional (vectorised numpy fallback; numba has no py3.14 wheel)
  * `pca` uses eigh rather than eig (covariance is symmetric; avoids complex)
  * two O(edges x cocycle) python loops in `get_coords_consistent` vectorised
    via sorted-key lookup -- same output, minutes faster at 800 landmarks
  * `sample_denoising1`'s unconditional print put behind `verbose`
  * ripser stands in for giotto-tda at maxdim > 1 when giotto is not installed
  * data loading (`spk_count` / exponential smoothing) replaced by the
    simulator in PART 1, which already produces smoothed rates

--------------------------------------------------------------------------
PIPELINE
--------------------------------------------------------------------------
  spikes (10 ms bins)
    -> Gaussian smoothing            (PART 1; stands in for the exponential
                                      smoothing the reference script applies
                                      to real spike trains)
    -> sqrt(rate)                    variance stabilisation
    -> linear temporal subsample, then keep the most active bins
    -> z-score cells, PCA to 6 components
    -> WHITEN (divide by sqrt of each eigenvalue), project to the unit sphere
    -> radial downsample at radius eps
    -> sample_denoising1 to n_points landmarks
    -> plain euclidean distance, truncated at the 40th percentile
    -> ripser persistent cohomology, Z/47
    -> circular coordinates from get_coords_consistent (one shared edge set,
       LLL-reduced to a consistent lattice basis)

The distance step is the substantive change from the earlier version of this
file, which used -log(UMAP membership). That is not a metric -- it violates
the triangle inequality -- and it manufactured long H2 bars on cleanly sampled
1D clouds, so a ring could out-score a torus on H2.

--------------------------------------------------------------------------
USAGE
--------------------------------------------------------------------------
  python topology_recovery.py
  python topology_recovery.py --decode
  python topology_recovery.py --n-points 1600 --eps 0.15   # reference settings

Requires: numpy, scipy, scikit-learn, matplotlib, ripser  (numba optional,
giotto-tda optional and only used at maxdim > 1).
    pip install numpy scipy scikit-learn matplotlib ripser
"""

import argparse
import os
import sys
import time

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
# NB: the "Agg" backend is selected inside main(), not at import time, so that
# importing this module from a notebook does not clobber the inline backend.

from scipy.ndimage import gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr
from scipy.spatial.distance import pdist, squareform
from sklearn import preprocessing

try:
    from ripser import ripser
except ImportError:  # pragma: no cover
    sys.exit("ripser is required:  pip install ripser")

try:
    import numba

    def _njit(**kw):
        return numba.njit(**kw)
except ImportError:  # pragma: no cover
    numba = None

    def _njit(**kw):
        def deco(f):
            return f
        return deco


# =========================================================================== #
#  PART 1 -- SIMULATE A TOROIDAL POPULATION                                   #
# =========================================================================== #

def _ou_process(n, dt, tau, sigma, rng):
    """Ornstein-Uhlenbeck process, used for the latent angular velocities."""
    x = np.zeros(n)
    a = np.exp(-dt / tau)
    s = sigma * np.sqrt(1.0 - a ** 2)
    for t in range(1, n):
        x[t] = a * x[t - 1] + s * rng.standard_normal()
    return x


def circular_walk(n, dt, tau=0.5, sigma=3.0, rng=None):
    """Smooth circular latent, wrapped to [0, 2pi). Covers S1 uniformly."""
    rng = np.random.default_rng() if rng is None else rng
    omega = _ou_process(n, dt, tau, sigma, rng)
    return np.cumsum(omega) * dt % (2 * np.pi)


def trajectory_2d(n, dt, box=150.0, speed=25.0, tau_head=0.6, rng=None):
    """Random-walk-with-momentum foraging trajectory in a square arena (cm)."""
    rng = np.random.default_rng() if rng is None else rng
    heading = _ou_process(n, dt, tau_head, 1.6, rng)
    heading = np.cumsum(heading) * dt * 3.0
    pos = np.zeros((n, 2))
    p = np.array([box / 2.0, box / 2.0])
    for t in range(n):
        v = speed * np.array([np.cos(heading[t]), np.sin(heading[t])])
        p = p + v * dt
        for d in (0, 1):                                   # reflecting walls
            if p[d] < 0:
                p[d] = -p[d]
                heading[t:] = (np.pi - heading[t:]) if d == 0 else -heading[t:]
            elif p[d] > box:
                p[d] = 2 * box - p[d]
                heading[t:] = (np.pi - heading[t:]) if d == 0 else -heading[t:]
        pos[t] = p
    return pos


def torus_rates(T, dt, N, kappa, rng, mode="latent", grid_spacing=30.0, box=150.0):
    """
    Grid-cell-like population on T^2.

    Each neuron has a preferred grid phase (phi1, phi2) drawn uniformly on the
    torus and a product-of-von-Mises tuning curve on it, so the population
    activity lies on a torus by construction.

    mode='latent'  : the two grid phases are sampled directly as independent
                     smooth circular walks. Coverage of T^2 is uniform by
                     construction. Default -- this is the clean ground truth.
    mode='spatial' : phases come from a foraging trajectory via the two grid
                     wave vectors k1, k2 (60 deg apart, hexagonal lattice).
                     More realistic (single cells get hexagonal spatial
                     ratemaps) but torus coverage within a finite session is
                     uneven, and at 150 cells that unevenness is enough to
                     cost you the second H1 bar on some seeds.
    """
    if mode == "spatial":
        pos = trajectory_2d(T, dt, box=box, rng=rng)
        kmag = 4 * np.pi / (np.sqrt(3) * grid_spacing)
        psi = rng.uniform(0, np.pi / 3)                    # module orientation
        k1 = kmag * np.array([np.cos(psi), np.sin(psi)])
        k2 = kmag * np.array([np.cos(psi + np.pi / 3), np.sin(psi + np.pi / 3)])
        th1 = (pos @ k1) % (2 * np.pi)
        th2 = (pos @ k2) % (2 * np.pi)
        extra = dict(x=pos[:, 0], y=pos[:, 1])
    else:
        th1 = circular_walk(T, dt, rng=rng)
        th2 = circular_walk(T, dt, rng=rng)
        extra = {}

    phi = rng.uniform(0, 2 * np.pi, size=(N, 2))
    r = np.exp(kappa * (np.cos(th1[:, None] - phi[None, :, 0]) - 1.0)
               + kappa * (np.cos(th2[:, None] - phi[None, :, 1]) - 1.0))
    return r, dict(theta1=th1, theta2=th2, phi=phi, **extra)


def simulate(cfg, rng):
    """Rates -> Poisson spikes -> Gaussian smoothing."""
    T = int(round(cfg.duration / cfg.dt))
    N = cfg.n_neurons

    # Optional heterogeneity. Off by default: a recovery test should first
    # establish that the pipeline works on the clean case. At 150 cells the
    # torus is close enough to the resolution limit that realistic values
    # (kappa-cv 0.25, rate-cv 0.3, frac-untuned 0.05) already cost you the
    # second H1 bar -- worth knowing, and worth exploring with these knobs.
    kappas = cfg.kappa * np.exp(rng.normal(0, cfg.kappa_cv, N))
    gains = np.exp(rng.normal(0, cfg.rate_cv, N))
    untuned = rng.random(N) < cfg.frac_untuned

    rates, latent = torus_rates(T, cfg.dt, N, kappas, rng, mode=cfg.torus_mode)
    rates = rates * gains[None, :]
    if untuned.any():                          # flat cells: Poisson noise only
        rates[:, untuned] = rates[:, untuned].mean(axis=0, keepdims=True)

    rates = rates * (cfg.mean_rate / rates.mean()) + cfg.baseline_rate
    spikes = rng.poisson(rates * cfg.dt).astype(float)

    sigma_bins = cfg.smooth_ms / (cfg.dt * 1000.0)
    sspikes = gaussian_filter1d(spikes, sigma_bins, axis=0, mode="nearest")

    latent["mean_rate_hz"] = float(spikes.sum() / (T * cfg.dt) / N)
    return sspikes, latent


# =========================================================================== #
#  PART 2 -- ANALYSIS                                                         #
# =========================================================================== #
#
#  This is the pups_tda_analysis.py pipeline, with its helpers lifted out of
#  tda_utils.py. Only the functions this pipeline actually calls are copied in,
#  so nothing here needs dreimac, kneed, shapely, skimage, statsmodels or
#  giotto-tda to be installed.
#
#  What changed relative to the earlier Gardner-notebook version of this file:
#
#    1. sqrt transform on the rate matrix (variance stabilisation)
#    2. PCA is followed by WHITENING (divide each component by sqrt of its
#       eigenvalue) and then projection onto the unit sphere
#    3. radial_downsampling at radius `eps` before the density subsample
#    4. sample_denoising1 replaces sample_denoising (fuzzy set built with
#       bSmooth=True, bProd=False, bNorm=False)
#    5. the distance handed to ripser is a PLAIN EUCLIDEAN distance matrix on
#       those normalised coordinates, truncated at a percentile of its own
#       values -- NOT the -log(fuzzy membership) geodesic. This is the single
#       most consequential change: the old metric is not a metric (no triangle
#       inequality) and manufactured long H2 bars on cleanly sampled 1D clouds.
#    6. circular coordinates come from get_coords_consistent, which solves all
#       requested cocycles against one shared edge set and then reduces them to
#       a consistent lattice basis (LLL), instead of one independent solve per
#       class.


@_njit(parallel=True, fastmath=True)
def _membership_strengths_numba(knn_indices, knn_dists, sigmas, rhos):
    """From the UMAP library, via tda_utils.py."""
    n_samples = knn_indices.shape[0]
    n_neighbors = knn_indices.shape[1]
    rows = np.zeros((n_samples * n_neighbors), dtype=np.int64)
    cols = np.zeros((n_samples * n_neighbors), dtype=np.int64)
    vals = np.zeros((n_samples * n_neighbors), dtype=np.float64)
    for i in range(n_samples):
        for j in range(n_neighbors):
            if knn_indices[i, j] == -1:
                continue
            if knn_indices[i, j] == i:
                val = 0.0
            elif knn_dists[i, j] - rhos[i] <= 0.0:
                val = 1.0
            else:
                val = np.exp(-((knn_dists[i, j] - rhos[i]) / (sigmas[i])))
            rows[i * n_neighbors + j] = i
            cols[i * n_neighbors + j] = knn_indices[i, j]
            vals[i * n_neighbors + j] = val
    return rows, cols, vals


@_njit(fastmath=True)
def _smooth_knn_dist_numba(distances, k, n_iter=64, local_connectivity=0.0,
                           bandwidth=1.0):
    """From the UMAP library, via tda_utils.py."""
    target = np.log2(k) * bandwidth
    rho = np.zeros(distances.shape[0])
    result = np.zeros(distances.shape[0])
    mean_distances = np.mean(distances)

    for i in range(distances.shape[0]):
        lo = 0.0
        hi = np.inf
        mid = 1.0
        ith_distances = distances[i]
        non_zero_dists = ith_distances[ith_distances > 0.0]
        if non_zero_dists.shape[0] >= local_connectivity:
            index = int(np.floor(local_connectivity))
            interpolation = local_connectivity - index
            if index > 0:
                rho[i] = non_zero_dists[index - 1]
                if interpolation > 1e-5:
                    rho[i] += interpolation * (
                        non_zero_dists[index] - non_zero_dists[index - 1]
                    )
            else:
                rho[i] = interpolation * non_zero_dists[0]
        elif non_zero_dists.shape[0] > 0:
            rho[i] = np.max(non_zero_dists)

        for _ in range(n_iter):
            psum = 0.0
            for j in range(1, distances.shape[1]):
                d = distances[i, j] - rho[i]
                if d > 0:
                    psum += np.exp(-(d / mid))
                else:
                    psum += 1.0
            if np.fabs(psum - target) < 1e-5:
                break
            if psum > target:
                hi = mid
                mid = (lo + hi) / 2.0
            else:
                lo = mid
                if hi == np.inf:
                    mid *= 2
                else:
                    mid = (lo + hi) / 2.0
        result[i] = mid
        if rho[i] > 0.0:
            mean_ith_distances = np.mean(ith_distances)
            if result[i] < 1e-3 * mean_ith_distances:
                result[i] = 1e-3 * mean_ith_distances
        else:
            if result[i] < 1e-3 * mean_distances:
                result[i] = 1e-3 * mean_distances
    return result, rho


# [mod] Vectorised numpy equivalents, used when numba is unavailable (it has no
# Python 3.14 wheel). Same algorithm, all rows bisected at once with converged
# rows frozen.

def _smooth_knn_dist_np(distances, k, n_iter=64, local_connectivity=0.0,
                        bandwidth=1.0):
    target = np.log2(k) * bandwidth
    n = distances.shape[0]

    rho = np.zeros(n)
    if local_connectivity > 0:
        index = int(np.floor(local_connectivity))
        interpolation = local_connectivity - index
        for i in range(n):
            nz = distances[i][distances[i] > 0.0]
            if nz.shape[0] == 0:
                continue
            if nz.shape[0] >= local_connectivity:
                if index > 0:
                    rho[i] = nz[index - 1]
                    if interpolation > 1e-5:
                        rho[i] += interpolation * (nz[index] - nz[index - 1])
                else:
                    rho[i] = interpolation * nz[0]
            else:
                rho[i] = np.max(nz)

    D = distances[:, 1:] - rho[:, None]
    pos = D > 0
    Dp = np.maximum(D, 0.0)

    lo = np.zeros(n)
    hi = np.full(n, np.inf)
    mid = np.ones(n)
    for _ in range(n_iter):
        psum = np.where(pos, np.exp(-Dp / mid[:, None]), 1.0).sum(axis=1)
        done = np.abs(psum - target) < 1e-5
        if done.all():
            break
        gt = psum > target
        new_hi = np.where(gt, mid, hi)
        new_lo = np.where(gt, lo, mid)
        new_mid = np.where(
            gt,
            (lo + mid) / 2.0,
            np.where(np.isinf(hi), mid * 2.0, (mid + hi) / 2.0),
        )
        hi = np.where(done, hi, new_hi)
        lo = np.where(done, lo, new_lo)
        mid = np.where(done, mid, new_mid)

    mean_distances = np.mean(distances)
    mean_ith = np.mean(distances, axis=1)
    floor = np.where(rho > 0.0, 1e-3 * mean_ith, 1e-3 * mean_distances)
    return np.maximum(mid, floor), rho


def _membership_strengths_np(knn_indices, knn_dists, sigmas, rhos):
    n, m = knn_indices.shape
    rows = np.repeat(np.arange(n, dtype=np.int64), m)
    cols = knn_indices.astype(np.int64).ravel()
    d = knn_dists - rhos[:, None]
    vals = np.exp(-np.maximum(d, 0.0) / sigmas[:, None])
    vals[d <= 0.0] = 1.0
    vals[knn_indices == np.arange(n)[:, None]] = 0.0
    missing = knn_indices == -1
    if missing.any():
        vals[missing] = 0.0
        rows[missing.ravel()] = 0
        cols[missing.ravel()] = 0
    return rows, cols, vals.ravel()


if numba is not None:
    smooth_knn_dist = _smooth_knn_dist_numba
    compute_membership_strengths = _membership_strengths_numba
else:
    smooth_knn_dist = _smooth_knn_dist_np
    compute_membership_strengths = _membership_strengths_np


# --------------------------------------------------------------------------- #
#  Dimensionality reduction and subsampling
# --------------------------------------------------------------------------- #

def pca(data, dim=2):
    """
    From tda_utils.py.

    Returns (components, evecs, evals[:dim], var_exp) -- four values, where the
    older Gardner-notebook `pca` returned three. `evals` is what the new
    pipeline whitens by, so it has to come back out.

    [mod] eigh instead of eig: the covariance is symmetric, so this is the same
    decomposition without the spurious complex parts the caller then has to
    strip with np.real.
    """
    if dim < 1:
        return data, None, np.array([0.0]), [0]
    R = np.cov(data, rowvar=False)
    evals, evecs = np.linalg.eigh(R)
    idx = np.argsort(evals)[::-1]
    evecs = evecs[:, idx]
    evals = evals[idx]
    evecs = evecs[:, :dim]
    tot = np.sum(evals)
    var_exp = [(i / tot) * 100 for i in sorted(evals[:], reverse=True)]
    components = np.dot(evecs.T, data.T).T
    return components, evecs, evals[:dim], var_exp


@_njit(parallel=False, fastmath=True)
def radial_downsampling(data_in, epsilon=0.1, startindex=-1):
    """
    From tda_utils.py. Greedy epsilon-net: walk the cloud keeping points at
    least `epsilon` apart, so the surviving sample has roughly uniform density
    regardless of how unevenly the trajectory dwelt.

    Pure numpy as written (the njit only makes it faster), so it runs unchanged
    when numba is absent.
    """
    n = data_in.shape[0]
    epsilon *= epsilon
    if startindex == -1:
        np.random.seed(0)
        startindex = np.random.randint(n)
    i = startindex
    inds = np.zeros(n,)
    inds1 = np.arange(n,)
    dists = np.zeros(n,)
    dists[i] = -1
    while (len(inds1) > 0):
        i = inds1[np.argmin(dists[inds1])]
        disttemp = np.sum(np.square(data_in[i, :] - data_in[inds1, :]), 1) - epsilon
        d1 = dists[inds1]
        dw = d1 - disttemp < 0
        d1[dw] = disttemp[dw]
        dists[inds1] = d1
        inds[i] = 1
        inds1 = inds1[disttemp > 0]
    inds = np.where(inds)[0]
    return inds


def sample_denoising1(data, k=10, num_sample=500, omega=1, metric="euclidean",
                      bSmooth=False, bProd=True, bNorm=True, verbose=False):
    """
    From tda_utils.py. Density-based landmark selection: build a fuzzy
    neighbourhood graph, greedily take the point of highest fuzzy degree,
    subtract its influence, repeat.

    Replaces the older `sample_denoising`. The differences that matter are the
    bProd / bNorm switches -- the pipeline runs it with bSmooth=True,
    bProd=False, bNorm=False, i.e. the symmetrised union a + a^T - a*a^T of
    smoothed memberships with no row normalisation.

    [mod] the original prints mean/median fuzzy degree on every call; that is
    behind `verbose` here so a shuffle null does not emit a thousand lines.
    """
    n = data.shape[0]
    X = squareform(pdist(data, metric))
    k = int(min(max(k, 2), n))
    knn_indices = np.argsort(X)[:, :k]
    knn_dists = X[np.arange(X.shape[0])[:, None], knn_indices].copy()
    if bSmooth:
        sigmas, rhos = smooth_knn_dist(knn_dists, k, local_connectivity=0)
    else:
        sigmas = np.ones(n)
        rhos = np.zeros(n)
    rows, cols, vals = compute_membership_strengths(knn_indices, knn_dists,
                                                    sigmas, rhos)
    result = coo_matrix((vals, (rows, cols)), shape=(n, n)).toarray()
    if bNorm:
        result /= np.sum(result, 1)[:, None]
    if bProd:
        X = result * result.T
    else:
        X = result + result.T - result * result.T
    F = np.sum(X, 1)
    if verbose:
        print(np.mean(F), np.median(F))
    num_sample = int(min(num_sample, n))
    Fs = np.zeros(num_sample)
    Fs[0] = np.max(F)
    i = np.argmax(F)
    inds_all = np.arange(n)
    inds_left = inds_all > -1
    inds_left[i] = False
    inds = [i]
    for j in np.arange(1, num_sample):
        F -= omega * X[i, :]
        Fmax = np.argmax(F[inds_left])
        Fs[j] = F[inds_left][Fmax]
        i = inds_all[inds_left][Fmax]
        inds_left[i] = False
        inds.extend([i])
    return inds, Fs


# --------------------------------------------------------------------------- #
#  Point cloud
# --------------------------------------------------------------------------- #

def prepare_point_cloud_full(sspikes, cfg):
    """
    Smoothed rates -> landmark point cloud, following pups_tda_analysis.py.

    Returns
    -------
    cloud        the whole normalised cloud after the activity cut (before the
                 radial and density subsamples), for plotting
    cloud_times  its indices into the original time axis
    var_exp      PCA variance explained, per component
    landmarks    the points actually handed to ripser
    land_times   their indices into the original time axis

    Steps, in order:
      sqrt(rate) -> linear temporal subsample -> keep the most active bins ->
      z-score cells -> PCA to cfg.dim -> whiten -> project to the unit sphere
      -> radial downsample at cfg.eps -> sample_denoising1 to cfg.n_points
    """
    data = np.sqrt(sspikes) if getattr(cfg, "sqrt_transform", True) else sspikes

    # linear sampling in time, then the activity cut
    T = data.shape[0]
    times_cube = np.arange(0, T, cfg.num_times)
    spksum = np.mean(data, 1)
    n_keep = int(min(cfg.active_times, len(times_cube)))
    movetimes0 = times_cube[np.sort(np.argsort(spksum[times_cube])[-n_keep:])]
    data_red = data[movetimes0, :]

    # PCA, whitening, projection to the unit sphere
    data_dim_red = preprocessing.scale(data_red, axis=0)
    data_dim_red, _, e2, var_exp = pca(data_dim_red, dim=cfg.dim)
    data_dim_red = np.real(data_dim_red)
    e2 = np.real(e2)
    data_dim_red /= np.sqrt(np.maximum(e2[:cfg.dim], 1e-12))
    norms = np.sqrt(np.sum(np.square(data_dim_red), 1))
    data_dim_red /= np.maximum(norms, 1e-12)[:, None]

    # radial downsample, then density-based landmarks
    startindex = int(np.argmax(np.sum(np.abs(data_dim_red), 1)))
    movetimes1 = radial_downsampling(data_dim_red, epsilon=cfg.eps,
                                     startindex=startindex)
    n_points = int(min(cfg.n_points, len(movetimes1)))
    k1 = int(max(cfg.k0 * len(movetimes1), 2))
    indstemp = sample_denoising1(data_dim_red[movetimes1, :], k=k1,
                                 num_sample=n_points, omega=1,
                                 metric=cfg.metric, bSmooth=True, bProd=False,
                                 bNorm=False)[0]
    indstemp = np.asarray(indstemp, dtype=int)

    keep = movetimes1[indstemp]
    return (data_dim_red, movetimes0, np.asarray(var_exp),
            data_dim_red[keep, :], movetimes0[keep])


def prepare_point_cloud(sspikes, cfg):
    """Landmarks only -- the three values the older API returned."""
    _, _, var_exp, landmarks, land_times = prepare_point_cloud_full(sspikes, cfg)
    return landmarks, land_times, var_exp


# --------------------------------------------------------------------------- #
#  Persistent cohomology
# --------------------------------------------------------------------------- #

def from_giotto_to_ripser(dgm):
    """From tda_utils.py: giotto's stacked array -> ripser's list of diagrams."""
    dgm_ret = []
    for i in range(int(np.max(dgm[:, 2])) + 1):
        dgm_ret.append(dgm[dgm[:, 2] == i, :2])
    if np.sum(np.isinf(dgm_ret[0])) == 0:
        dgm_ret[0] = np.concatenate(
            (dgm_ret[0], np.array([0, np.inf])[np.newaxis, :]))
    return dgm_ret


def run_persistence(landmarks, cfg):
    """
    Persistent cohomology of the landmark cloud, following pups_tda_analysis.py.

    Plain pairwise distance (cfg.metric, 'euclidean' in the new pipeline) on the
    whitened, sphere-normalised PCA coordinates, truncated at the
    cfg.thresh_pct-th percentile of its own finite values. ripser is always run
    at maxdim=1 with cocycles, because the circular coordinates need them; when
    cfg.maxdim > 1 the diagram itself comes from a second pass, giotto-tda's
    VietorisRipsPersistence if it is installed and ripser otherwise.
    """
    X = squareform(pdist(landmarks, cfg.metric))
    if getattr(cfg, "thresh", None) is not None:
        thresh = float(cfg.thresh)
    else:
        thresh = float(np.percentile(X[~np.isinf(X)],
                                     getattr(cfg, "thresh_pct", 40)))

    persistence = ripser(X, maxdim=1, coeff=cfg.coeff, do_cocycles=True,
                         distance_matrix=True, thresh=thresh)
    dgms = persistence["dgms"]

    if cfg.maxdim > 1:
        dgms = None
        if getattr(cfg, "use_giotto", True):
            try:
                from gtda.homology import VietorisRipsPersistence
                VR = VietorisRipsPersistence(
                    homology_dimensions=list(range(cfg.maxdim + 1)),
                    metric="precomputed", coeff=cfg.coeff,
                    max_edge_length=thresh, collapse_edges=False, n_jobs=None)
                dgms = from_giotto_to_ripser(VR.fit_transform([X])[0])
            except ImportError:
                pass
        if dgms is None:
            # [mod] ripser computes the same diagrams; giotto is only faster on
            # some inputs, and it is one more dependency to install.
            dgms = ripser(X, maxdim=cfg.maxdim, coeff=cfg.coeff,
                          distance_matrix=True, thresh=thresh)["dgms"]

    return {"dgms": dgms,
            "cocycles": persistence["cocycles"],
            "dperm2all": persistence["dperm2all"],
            "X": X,
            "thresh": thresh}


def lifetimes(dgms, dim):
    """Finite bar lifetimes in homology dimension `dim`, sorted descending."""
    if dim >= len(dgms) or len(dgms[dim]) == 0:
        return np.array([])
    d = np.array(dgms[dim], dtype=float)
    d = d[np.isfinite(d[:, 1])]
    if len(d) == 0:
        return np.array([])
    return np.sort(d[:, 1] - d[:, 0])[::-1]


def shuffle_null(sspikes, cfg, rng, n_shuffles, verbose=True):
    """
    Roll null: circularly shift each cell independently, rerun the whole
    pipeline, record the longest bar per dimension. That distribution is the
    noise floor a real bar has to clear.
    """
    T = sspikes.shape[0]
    out = {d: [] for d in range(cfg.maxdim + 1)}
    for s in range(n_shuffles):
        t0 = time.time()
        rolled = np.empty_like(sspikes)
        for n in range(sspikes.shape[1]):
            rolled[:, n] = np.roll(sspikes[:, n], rng.integers(0, T))
        lm = prepare_point_cloud(rolled, cfg)[0]
        pers = run_persistence(lm, cfg)
        for d in range(cfg.maxdim + 1):
            lt = lifetimes(pers["dgms"], d)
            out[d].append(float(lt[0]) if len(lt) else 0.0)
        if verbose:
            print("     shuffle %d/%d  (%.0fs)  max lives: %s"
                  % (s + 1, n_shuffles, time.time() - t0,
                     " ".join("%.3f" % out[d][-1] for d in out)), flush=True)
    return {d: np.array(v) for d, v in out.items()}


def _gap_betti(lt, gap_factor, min_frac, floor):
    """
    Descriptive gap rule, used when no shuffle null is available.

    Candidates are bars at least `min_frac` of the longest bar in that
    dimension and at least `floor` in absolute terms. Betti = the largest
    candidate count b such that bar b is at least `gap_factor` times longer
    than bar b+1; 0 if no such gap exists.

    Built to reject two things a naive "biggest gap" rule gets wrong: several
    comparably long noise bars with no clean separation, and a dimension with
    no signal at all, where a 3x ratio between two negligible bars would
    otherwise read as significant.
    """
    if len(lt) == 0:
        return 0
    ncand = int(np.sum((lt >= min_frac * lt[0]) & (lt >= floor)))
    b = 0
    for i in range(1, min(ncand, len(lt)) + 1):
        nxt = lt[i] if i < len(lt) else 0.0
        if nxt <= 0 or lt[i - 1] / nxt >= gap_factor:
            b = i
    return b


def call_betti(dgms, cfg, null=None):
    """
    Count significant bars per dimension.

    With a shuffle null: a bar counts if it is longer than every bar the
    shuffles produced in that dimension (p < 1/n_shuffles). That is the
    calibrated criterion. Without one: `_gap_betti`, a descriptive heuristic.
    """
    res = {}
    tops = [lifetimes(dgms, d)[0] for d in range(1, cfg.maxdim + 1)
            if len(lifetimes(dgms, d))]
    floor = cfg.min_abs_frac * max(tops) if tops else 0.0

    for d in range(cfg.maxdim + 1):
        lt = lifetimes(dgms, d)
        if d == 0:
            res[d] = dict(betti=1, criterion="H0 fixed to 1 (single component)",
                          lifetimes=lt[:6])
        elif null is not None and len(null.get(d, [])) > 0:
            thr = float(np.max(null[d]))
            res[d] = dict(betti=int(np.sum(lt > thr)), threshold=thr,
                          criterion="> max of %d shuffles (%.3f)" % (len(null[d]), thr),
                          lifetimes=lt[:6])
        else:
            res[d] = dict(betti=_gap_betti(lt, cfg.gap_factor, cfg.min_frac, floor),
                          criterion="gap heuristic (x%.1f, >=%.0f%%, floor %.3f)"
                                    % (cfg.gap_factor, 100 * cfg.min_frac, floor),
                          lifetimes=lt[:6])
    return res


# --------------------------------------------------------------------------- #
#  Circular coordinates -- get_coords_consistent and its lattice reduction
# --------------------------------------------------------------------------- #

def gs_cofficient(v1, v2):
    """From tda_utils.py."""
    return np.dot(v2, v1) / np.dot(v1, v1)


def proj(v1, v2):
    """From tda_utils.py. Projects v2 onto v1."""
    return gs_cofficient(v1, v2) * v1


def GS(B):
    """Gram-Schmidt. From tda_utils.py."""
    n = len(B)
    A = np.zeros((n, n))
    A[:, 0] = B[:, 0]
    for i in range(1, n):
        Ai = B[:, i]
        for j in range(0, i):
            Ai = Ai - proj(B[:, j], Ai)
        A[:, i] = Ai
    return A


def LLL(B, delta=3 / 4, thr=0.5):
    """Lattice basis reduction. From tda_utils.py."""
    B = B.copy()
    Q = GS(B)
    change = np.eye(B.shape[0])

    def mu(i, j):
        v = B[:, i]
        u = Q[:, j]
        return np.dot(v, u) / np.dot(u, u)

    n, k = len(B), 1
    while k < n:
        for j in reversed(range(k)):
            if abs(mu(k, j)) > thr:
                mu_kj = mu(k, j)
                B[:, k] = B[:, k] - round(mu_kj) * B[:, j]
                change[:, k] = change[:, k] - round(mu_kj) * change[:, j]
                Q = GS(B)
        if np.dot(Q[:, k], Q[:, k]) > (delta - mu(k, k - 1) ** 2) * (
                np.dot(Q[:, k - 1], Q[:, k - 1])):
            k = k + 1
        else:
            B_k = B[:, k].copy()
            B_k1 = B[:, k - 1].copy()
            B[:, k], B[:, k - 1] = B_k1, B_k
            change_k = change[:, k].copy()
            change_k1 = change[:, k - 1].copy()
            change[:, k], change[:, k - 1] = change_k1, change_k
            Q = GS(B)
            k = max(k - 1, 1)
    return B, change


def reduce_circular_coordinates(circ_coords, gram_matrix, thr=0.5):
    """From tda_utils.py."""
    lattice_red_input = np.linalg.cholesky(gram_matrix)
    new_vectors, change_basis = LLL(lattice_red_input.T, thr=thr)
    change_basis = change_basis.T
    new_gram_matrix = new_vectors.T @ new_vectors
    new_circ_coords = (change_basis @ circ_coords) % 1
    return new_circ_coords, new_gram_matrix, change_basis


def get_coords_consistent(diagrams, X, cocycles, coeff, ph_classes=(0, 1),
                          cthr=0.99, bConsistent=False, bTogether=False,
                          corr_thr=0.5):
    """
    Circular coordinates from the persistent 1-cocycles. From tda_utils.py.

    With bConsistent and more than one class, every cocycle is solved against
    the SAME edge set (all pairs closer than one shared threshold), and the
    resulting coordinates are then reduced to a consistent lattice basis. That
    is what stops the two torus coordinates coming back as two copies of the
    same generator.

    [mod] two inner loops that were O(edges x cocycle) and O(edges x vertices)
    python are vectorised here via sorted-key lookup. Same output, but the
    original takes minutes at 800 landmarks.
    """
    ph_classes = list(ph_classes)
    n_landmarks = len(X)
    edges1 = []
    if bConsistent and (not bTogether) and (len(ph_classes) > 1):
        bTogether = True
    if bTogether:
        d = X.copy()
        cpick = np.max(ph_classes) + 1
        lives1 = np.diff(diagrams[1], axis=1)[:, 0]
        maxb = 0
        mind = np.inf
        for cc in (np.argsort(lives1)[-cpick:]):
            maxb = max(maxb, diagrams[1][cc][0])
            mind = min(mind, diagrams[1][cc][1])
        eps = (maxb + (mind - maxb) * cthr)
        if eps < 0:
            return None
        if np.isinf(eps):
            eps = np.max(d[~np.isinf(d)])
        d[np.tril_indices(n_landmarks)] = np.inf
        edges1 = np.array(np.where(d <= eps)).T
        verts = np.array(np.unique(edges1))
    num_edges1 = len(edges1)
    num_circ = len(ph_classes)
    births1 = diagrams[1][:, 0]
    deaths1 = diagrams[1][:, 1]
    lives1 = deaths1 - births1
    iMax = np.argsort(lives1)
    Ys = []
    coords1 = np.zeros((num_circ, n_landmarks))

    for it, c in enumerate(ph_classes):
        cocycle = np.array(cocycles[iMax[-(c + 1)]], dtype=float).copy()
        zint = np.where(coeff - cocycle[:, 2] < cocycle[:, 2])
        cocycle[zint, 2] = cocycle[zint, 2] - coeff
        if not bTogether:
            d = X.copy()
            eps = (births1[iMax[-(c + 1)]]
                   + (deaths1[iMax[-(c + 1)]] - births1[iMax[-(c + 1)]]) * cthr)
            if eps < 0:
                return None
            if np.isinf(eps):
                eps = np.max(d[~np.isinf(d)])
            d[np.tril_indices(n_landmarks)] = np.inf
            edges1 = np.array(np.where(d <= eps)).T
            num_edges1 = len(edges1)
            verts = np.array(np.unique(edges1))
        if num_edges1 == 0:
            return None

        # [mod] vectorised edge lookup. np.where on an upper-triangular matrix
        # returns rows in lexicographic order, so the composite keys are sorted
        # and searchsorted can replace the per-cocycle-entry scan.
        keys = edges1[:, 0].astype(np.int64) * n_landmarks + edges1[:, 1]
        values = np.zeros(num_edges1)
        ci = cocycle[:, 0].astype(np.int64)
        cj = cocycle[:, 1].astype(np.int64)
        cv = cocycle[:, 2]
        for sign, (a, b) in ((1.0, (ci, cj)), (-1.0, (cj, ci))):
            q = a * n_landmarks + b
            pos = np.searchsorted(keys, q)
            ok = pos < len(keys)
            pos_ok = np.where(ok, pos, 0)
            ok &= keys[pos_ok] == q
            if sign > 0:
                found_fwd = ok.copy()
                values[pos[ok]] = cv[ok]
            else:
                ok &= ~found_fwd          # forward match takes precedence
                values[pos[ok]] = -cv[ok]

        # [mod] vectorised vertex remap
        vmap = np.full(n_landmarks, -1, dtype=np.int64)
        vmap[verts] = np.arange(len(verts))
        col = np.empty(num_edges1 * 2, dtype=np.int64)
        col[0::2] = vmap[edges1[:, 0]]
        col[1::2] = vmap[edges1[:, 1]]
        row = np.repeat(np.arange(num_edges1), 2)
        val = np.tile(np.array([-1, 1]), num_edges1)

        A = coo_matrix((val, (row, col)), shape=(num_edges1, len(verts)))
        coords1[it, verts] = lsqr(A, values)[0]
        Ys.append(values - A.dot(coords1[it, verts]))
        coords1[it, :] = (coords1[it, :] % 1)

    if bConsistent and bTogether:
        W = coo_matrix((np.ones(num_edges1),
                        (np.arange(num_edges1), np.arange(num_edges1))),
                       shape=(num_edges1, num_edges1)).tocsr()
        gram_matrix = np.zeros((len(Ys), len(Ys)))
        for i in range(len(Ys)):
            for j in range(len(Ys)):
                gram_matrix[i, j] = Ys[i].T @ W @ Ys[j]
        circ_coords_consistent, ngm, cb = reduce_circular_coordinates(
            coords1, gram_matrix, thr=corr_thr)
        return coords1, circ_coords_consistent, cb, gram_matrix
    return coords1


def decode_circular(pers, cfg, num_circ=2):
    """
    Circular coordinates for the `num_circ` most persistent H1 classes,
    following pups_tda_analysis.py. Returned in radians, shape
    (num_circ, n_landmarks).

    Note on the last line of the reference script. It unpacks the already-
    reduced coordinates and then applies the change of basis a second time
    (`coords_ds = (cb @ coords_ds) % 1`). That is reproduced here because
    `corr_thr = 1` makes LLL's length-reduction step almost never fire, so `cb`
    comes back at or very near the identity and the second application is a
    no-op. Set cfg.apply_cb = False to skip it.
    """
    X = pers.get("X")
    if X is None:
        X = pers["dperm2all"]
    diagrams = pers["dgms"]
    cocycles = pers["cocycles"][1]
    ph_classes = list(range(num_circ))
    corr_thr = getattr(cfg, "corr_thr", 1)

    out = get_coords_consistent(diagrams, X, cocycles, coeff=cfg.coeff,
                                ph_classes=ph_classes, cthr=cfg.dec_thresh,
                                bConsistent=True, corr_thr=corr_thr)
    if out is None:
        raise RuntimeError("get_coords_consistent found no usable edge set "
                           "(threshold below the smallest distance)")
    if isinstance(out, tuple):
        _, coords, cb, _ = out
        if getattr(cfg, "apply_cb", True):
            coords = (cb @ coords) % 1
    else:
        coords = out                       # single class: no basis to reduce
    return np.asarray(coords) * 2 * np.pi


def circ_corr(a, b):
    """Circular-circular correlation (Fisher & Lee)."""
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m], b[m]
    if len(a) < 10:
        return np.nan
    a = a - np.angle(np.mean(np.exp(1j * a)))
    b = b - np.angle(np.mean(np.exp(1j * b)))
    num = np.sum(np.sin(a) * np.sin(b))
    den = np.sqrt(np.sum(np.sin(a) ** 2) * np.sum(np.sin(b) ** 2))
    return num / den if den > 0 else np.nan


# --------------------------------------------------------------------------- #
#  Plotting (used by the command-line path; the notebook draws its own)
# --------------------------------------------------------------------------- #

def plot_barcode(dgms, betti, cfg, null, path, expected=(1, 2, 1),
                 label="Simulated torus"):
    ndim = cfg.maxdim + 1
    fig, axes = plt.subplots(ndim, 1, figsize=(6.0, 1.9 * ndim), squeeze=False)
    colors = [(0.15, 0.15, 0.15), (0.0, 0.55, 0.2), (0.75, 0.25, 0.1)]

    finite = np.concatenate([np.array(dgms[d])[np.isfinite(np.array(dgms[d])[:, 1])].ravel()
                             for d in range(ndim) if len(dgms[d])])
    xmax = np.nanmax(finite) * 1.05 if len(finite) else 1.0

    for d in range(ndim):
        ax = axes[d][0]
        dd = np.array(dgms[d], dtype=float)
        if len(dd):
            dd[np.isinf(dd[:, 1]), 1] = xmax
            life = dd[:, 1] - dd[:, 0]
            order = np.argsort(life)[-cfg.n_bars:]
            order = order[np.argsort(dd[order, 0])[::-1]]
            ax.barh(0.5 + np.arange(len(order)), life[order], height=0.85,
                    left=dd[order, 0], color=colors[d], linewidth=0)
            if null is not None and len(null.get(d, [])) and d > 0:
                thr = float(np.max(null[d]))
                x0 = dd[order, 0]
                ax.fill_betweenx(0.5 + np.arange(len(order)), x0, x0 + thr,
                                 color=(1.0, 0.55, 0.1), alpha=0.3, zorder=-2,
                                 label="shuffle null")
                ax.legend(fontsize=7, loc="lower right", frameon=False)
        ax.set_xlim(0, xmax)
        ax.set_yticks([])
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.set_ylabel("$H_%d$" % d, rotation=0, labelpad=14, fontsize=12,
                      va="center")

    got = tuple(betti[d]["betti"] for d in range(ndim))
    exp = tuple(expected)[:ndim]
    fig.suptitle("%s -- expected %s, recovered %s  [%s]\n"
                 "Z/%d, %d landmarks, %s metric, %d neurons"
                 % (label, str(exp), str(got),
                    "OK" if got == exp else "MISMATCH",
                    cfg.coeff, cfg.n_points, cfg.metric, cfg.n_neurons),
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print("  wrote %s" % path)


def plot_cloud(landmarks, color, path):
    fig = plt.figure(figsize=(9, 3.2))
    for j, (a, b) in enumerate(((0, 1), (0, 2), (1, 2))):
        ax = fig.add_subplot(1, 3, j + 1, projection="3d")
        ax.scatter(landmarks[:, a], landmarks[:, b], landmarks[:, 3],
                   s=5, c=color, cmap="hsv")
        ax.set_title("PC%d / PC%d / PC4" % (a + 1, b + 1), fontsize=9)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
    fig.suptitle("Landmark cloud, coloured by ground-truth grid phase 1",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print("  wrote %s" % path)


def plot_decoding(coords, latent, path):
    keys = [k for k in ("theta1", "theta2") if k in latent]
    ncirc = coords.shape[0]
    fig, axes = plt.subplots(ncirc, len(keys) + 1,
                             figsize=(3.0 * (len(keys) + 1), 2.8 * ncirc),
                             squeeze=False)
    for c in range(ncirc):
        for i, k in enumerate(keys):
            ax = axes[c][i]
            ax.plot(latent[k], coords[c] % (2 * np.pi), ".", ms=2, alpha=0.5)
            ax.set_xlabel("true %s" % k)
            ax.set_ylabel("decoded C%d" % (c + 1))
            ax.set_title("circ-corr = %.2f" % circ_corr(latent[k], coords[c]),
                         fontsize=9)
        ax = axes[c][-1]
        if ncirc >= 2:
            ax.plot(coords[0] % (2 * np.pi), coords[1] % (2 * np.pi), ".", ms=2)
            ax.set_xlabel("decoded C1"); ax.set_ylabel("decoded C2")
        ax.set_title("decoded coordinates", fontsize=9)
    fig.suptitle("Circular coordinates from the H1 cocycles", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print("  wrote %s" % path)



# =========================================================================== #
#  MAIN                                                                       #
# =========================================================================== #

def main():
    p = argparse.ArgumentParser(
        description="Simulate a toroidal spiking population and test its "
                    "topology with the Gardner et al. 2022 pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    g = p.add_argument_group("simulation")
    g.add_argument("--n-neurons", type=int, default=150)
    g.add_argument("--duration", type=float, default=900.0, help="seconds")
    g.add_argument("--dt", type=float, default=0.01, help="bin width, s")
    g.add_argument("--kappa", type=float, default=2.0,
                   help="tuning sharpness; 2.0 gives a peak/mean rate ratio of "
                        "~10, in the grid-cell range. Above ~3 the population "
                        "goes too sparse to resolve T^2 at 150 cells")
    g.add_argument("--mean-rate", type=float, default=3.0, help="Hz")
    g.add_argument("--baseline-rate", type=float, default=0.1, help="Hz")
    g.add_argument("--smooth-ms", type=float, default=100.0,
                   help="Gaussian sigma, ms (paper: 50; 100 buys SNR at 150 cells)")
    g.add_argument("--torus-mode", default="latent", choices=["latent", "spatial"],
                   help="'latent' samples the two grid phases directly; "
                        "'spatial' derives them from a foraging trajectory "
                        "(hexagonal ratemaps, uneven torus coverage)")
    g.add_argument("--kappa-cv", type=float, default=0.0,
                   help="log-normal spread of tuning sharpness across cells")
    g.add_argument("--rate-cv", type=float, default=0.0,
                   help="log-normal spread of peak rates across cells")
    g.add_argument("--frac-untuned", type=float, default=0.0,
                   help="fraction of cells with flat tuning (Poisson noise only)")

    a = p.add_argument_group("topology (pups_tda_analysis.py values in brackets)")
    a.add_argument("--dim", type=int, default=6, help="[6] PCA dimensions")
    a.add_argument("--metric", default="euclidean", help="[euclidean]")
    a.add_argument("--coeff", type=int, default=47, help="[47] field Z/p")
    a.add_argument("--maxdim", type=int, default=2,
                   help="[1] max homology dim; 2 is needed for the torus H2")
    a.add_argument("--num-times", type=int, default=5,
                   help="temporal stride in bins (the reference script sets a "
                        "target count, numt, instead)")
    a.add_argument("--active-times", type=int, default=8000,
                   help="most-active bins kept (reference: perc=0.5 of them)")
    a.add_argument("--eps", type=float, default=0.15,
                   help="[0.15] radial-downsampling radius on the unit sphere")
    a.add_argument("--k0", type=float, default=0.05,
                   help="[0.05] knn for sample_denoising1, as a fraction of the "
                        "radially downsampled cloud")
    a.add_argument("--n-points", type=int, default=1600, help="[1600] landmarks")
    a.add_argument("--thresh-pct", type=float, default=40.0,
                   help="[40] percentile of the distance matrix used as the "
                        "ripser filtration cutoff")
    a.add_argument("--thresh", type=float, default=None,
                   help="absolute filtration cutoff, overrides --thresh-pct")
    a.add_argument("--dec-thresh", type=float, default=0.99,
                   help="[0.99] cocycle threshold (cthr)")
    a.add_argument("--corr-thr", type=float, default=1.0,
                   help="[1] LLL length-reduction threshold in "
                        "get_coords_consistent")
    a.add_argument("--no-sqrt", dest="sqrt_transform", action="store_false",
                   help="skip the sqrt variance-stabilising transform")
    a.add_argument("--no-giotto", dest="use_giotto", action="store_false",
                   help="always use ripser at maxdim > 1, even if giotto-tda "
                        "is installed")

    o = p.add_argument_group("test / output")
    o.add_argument("--n-shuffles", type=int, default=0,
                   help="roll-shuffle null runs (paper uses 1000; 5-20 is "
                        "enough for a sanity check). 0 = gap heuristic only")
    o.add_argument("--gap-factor", type=float, default=2.5,
                   help="no-null heuristic: required lifetime ratio at the cut")
    o.add_argument("--min-frac", type=float, default=0.5,
                   help="no-null heuristic: bars below this fraction of the "
                        "longest bar in a dimension are never counted")
    o.add_argument("--min-abs-frac", type=float, default=0.15,
                   help="no-null heuristic: bars below this fraction of the "
                        "longest bar across dimensions >=1 are never counted")
    o.add_argument("--n-bars", type=int, default=30, help="bars drawn per panel")
    o.add_argument("--decode", action="store_true",
                   help="decode circular coordinates from the H1 cocycles and "
                        "compare them to the ground-truth grid phases")
    o.add_argument("--seed", type=int, default=0)
    o.add_argument("--out", default="results")
    cfg = p.parse_args()

    matplotlib.use("Agg")            # headless: this is the command-line path
    os.makedirs(cfg.out, exist_ok=True)
    cfg.apply_cb = True
    if cfg.n_points >= cfg.active_times:
        sys.exit("--n-points must be smaller than --active-times")

    print("=" * 74)
    print("Torus recovery test -- simulate T^2, run the Gardner et al. pipeline")
    print("  %d neurons, %.0f s at %.0f ms bins, %d landmarks, maxdim %d, Z/%d"
          % (cfg.n_neurons, cfg.duration, cfg.dt * 1000, cfg.n_points,
             cfg.maxdim, cfg.coeff))
    print("  expected Betti numbers: (1, 2, 1)")
    if numba is None:
        print("  [numba not installed -- using the vectorised numpy fallback]")
    if cfg.n_shuffles == 0:
        print("  [no shuffle null: the Betti call is a heuristic, not a test.")
        print("   Rerun with --n-shuffles 5 or more before believing H2.]")
    print("=" * 74)

    rng = np.random.default_rng(cfg.seed)

    t0 = time.time()
    sspikes, latent = simulate(cfg, rng)
    print("\n  simulated: %d bins x %d neurons, mean rate %.2f Hz  (%.0fs)"
          % (sspikes.shape[0], sspikes.shape[1], latent["mean_rate_hz"],
             time.time() - t0), flush=True)

    t0 = time.time()
    landmarks, land_times, var_exp = prepare_point_cloud(sspikes, cfg)
    # the new `pca` reports variance for every component, not just the kept
    # ones, so this has to be sliced or it always prints 100%
    print("  landmarks: %d points in %dD, PCA var explained %.1f%%  (%.0fs)"
          % (landmarks.shape[0], cfg.dim, float(np.sum(var_exp[:cfg.dim])),
             time.time() - t0), flush=True)

    t0 = time.time()
    pers = run_persistence(landmarks, cfg)
    print("  ripser done (%.0fs)" % (time.time() - t0), flush=True)

    null = None
    if cfg.n_shuffles > 0:
        print("  shuffle null (%d runs):" % cfg.n_shuffles)
        null = shuffle_null(sspikes, cfg, rng, cfg.n_shuffles)

    betti = call_betti(pers["dgms"], cfg, null)
    got = tuple(betti[d]["betti"] for d in range(cfg.maxdim + 1))
    exp = (1, 2, 1)[:cfg.maxdim + 1]
    print("\n  RESULT  expected %s   recovered %s   %s"
          % (str(exp), str(got), "OK" if got == exp else "*** MISMATCH ***"))
    for d in range(cfg.maxdim + 1):
        print("     H%d  %-42s  top lifetimes: %s"
              % (d, betti[d]["criterion"],
                 " ".join("%.2f" % x for x in betti[d]["lifetimes"][:5])))

    if cfg.decode and cfg.maxdim >= 1:
        try:
            coords = decode_circular(pers, cfg, 2)
            lat_sub = {k: v[land_times] for k, v in latent.items()
                       if isinstance(v, np.ndarray) and v.ndim == 1
                       and len(v) == sspikes.shape[0]}
            for c in range(2):
                cc = [abs(circ_corr(lat_sub[k], coords[c]))
                      for k in ("theta1", "theta2") if k in lat_sub]
                print("     decoded C%d vs ground-truth phases: |circ-corr| = %s"
                      % (c + 1, " ".join("%.2f" % x for x in cc)))
            plot_decoding(coords, lat_sub, os.path.join(cfg.out, "decoding.png"))
        except Exception as e:                          # decoding is fragile
            print("  decoding failed: %r" % (e,))

    plot_barcode(pers["dgms"], betti, cfg, null,
                 os.path.join(cfg.out, "barcode.png"))
    plot_cloud(landmarks, latent["theta1"][land_times],
               os.path.join(cfg.out, "point_cloud.png"))

    save = dict(landmarks=landmarks, land_times=land_times)
    for d, dg in enumerate(pers["dgms"]):
        save["dgm%d" % d] = np.asarray(dg, dtype=float)
        if null is not None:
            save["null%d" % d] = null[d]
    np.savez_compressed(os.path.join(cfg.out, "persistence.npz"), **save)
    print("  wrote %s" % os.path.join(cfg.out, "persistence.npz"))
    print("=" * 74)


if __name__ == "__main__":
    main()
