# Image Inpainting with the Fast Marching Method

A MATLAB implementation of mask-guided grayscale and RGB image restoration inspired by Telea's fast marching inpainting method. It propagates an arrival-time field from known boundary pixels into missing regions and reconstructs pixels using local direction, distance, and level-set weights.

## Method

1. Identify the known pixels bordering the mask.
2. Solve the discrete Eikonal equation with a priority-ordered binary min-heap, updating tentative arrival times whenever improved.
3. Estimate signed distances around the mask boundary and local propagation normals.
4. Reconstruct masked pixels in ascending accepted arrival-time order using only already-known pixel values.

For a known neighboring pixel q and a target pixel p, the reconstruction weight combines inverse-square spatial distance, directional alignment with the arrival-time gradient, and arrival-time similarity. Weights are normalized before calculating the weighted mean of the neighborhood values.

This is a **Telea-inspired weighted interpolation** implementation, not an exact reproduction of the original first-order intensity extrapolation formula. It is intended for small holes, scratches and thin defects, rather than large missing semantic regions.

## Quick start

Requires MATLAB (R2023b recommended). No Image Processing Toolbox is required by the core implementation.

```matlab
% Run a reproducible synthetic RGB restoration example
run_demo

% Restore your own image (nonzero mask pixels are missing)
image = imread('input.png');
mask = imread('mask.png');
if ndims(mask) == 3
    mask = any(mask ~= 0, 3);
end
restored = inpaint(image, mask ~= 0, 5);
imwrite(restored, 'restored.png');
```

Or use the file interface:

```matlab
inpaint_file('input.png', 'mask.png', 'restored.png', 5);
```

Use a binary mask whose white/nonzero pixels specify the regions to fill. The default neighborhood radius is 5 pixels; radius must be a positive integer. The solver accepts RGB or grayscale numeric/logical images, preserves the original class and leaves unmasked pixels unchanged.

## Demo

The included synthetic reference image, damaged image, and mask are generated from a smooth color field and thin geometric defects. Run `run_demo` to compute the restored image, comparison panel, and masked RMSE/PSNR. Synthetic inputs are provided so the example does not depend on third-party photographs.

![Synthetic damaged image](examples/damaged.png)
![Binary mask](examples/mask.png)

Independent numerical reference preview (original, damaged, reconstructed; produced by a Python implementation of the same algorithm, **not** a MATLAB execution):

![Restoration comparison](examples/reference_solver_comparison.png)

For this smooth synthetic case, the reference solver filled 1,091 pixels with a masked RMSE of 0.002585 (51.75 dB PSNR for data in [0, 1]). These are reference-check results, not independently measured MATLAB results.

## Tests

```matlab
addpath('tests');
run_tests;
```

The tests check constant-intensity reconstruction, grayscale/RGB handling, holes touching image boundaries, preservation of known pixels, empty-mask behavior, one-dimensional inputs, invalid masks, and monotonic Eikonal propagation.

A GitHub Actions workflow is provided to execute the MATLAB tests and demo. Local MATLAB execution was blocked by license-service connectivity; the numerical approach was separately checked with an independent Python implementation. The MATLAB workflow is the authoritative executable verification.

## Structure

```text
inpaint.m          Main inpainting function
fast_marching.m    Priority-queue Eikonal solver
inpaint_file.m      File-based convenience interface
run_demo.m          Reproducible synthetic experiment
examples/           Synthetic demo inputs
tests/run_tests.m   Regression tests
.github/workflows/  MATLAB CI
```

## Reference

A. Telea, "An Image Inpainting Technique Based on the Fast Marching Method," Journal of Graphics Tools, 9(1), 23–34, 2004. doi: 10.1080/10867651.2004.10487596.

