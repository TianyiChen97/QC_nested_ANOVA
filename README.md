# QC nested ANOVA for brain organoid MEA data

Quality control and variance quantification over runs > wells > electrodes, using each electrode's inter-spike-interval (ISI) distribution.

## Current analysis: PCA embedding of ISI distributions (`pca_embedding_site/`)

Each electrode's ISI distribution is represented by its empirical quantile function of log10(ISI in ms) on 200 levels. PCA of these quantile functions is classical MDS of the 2-Wasserstein distance matrix, so no distance matrix has to be built. Well and run means are averages of points, which equals the embedding of the well and run barycenters.

The interactive pages are static HTML: open `pca_embedding_site/2d/index.html` (PC1 vs PC2, the main version) or `pca_embedding_site/index.html` (3D, PC1 to PC3) through any web server, for example `python -m http.server` from the repository root. They show:

- electrodes, well means and run means, colored by run with shades by well;
- QC ellipses for a new well from a new run and for a new run (95%, cutoff by parametric bootstrap);
- post hoc tests (2D page): each run against the other runs, and each well against its sister wells, with the Bonferroni acceptance ellipse;
- a hover box with ISI summaries and the barycenter density.

`pca_embedding_site/build_data.py` rebuilds the data files (`python build_data.py 3` for the 3D page, `python build_data.py 2` for the 2D page). It needs the per-electrode ISI and quantile files, which are not in this repository because of their size; set `QC_DIST_DIR` to the local `distribution_gmm_wasserstein` folder.

## Earlier analyses (`older analysis/`)

- Scalar nested ANOVA on ln(mean ISI < 200 ms): `code/`, `early/`, `mid/`, `late/`.
- Nested Fréchet (2-Wasserstein) ANOVA on per-electrode distributions: `distribution_gmm_wasserstein/`.
