[![DOI](https://zenodo.org/badge/github/1426141693.svg)](https://doi.org/10.5281/zenodo.25130477)  
# AdaptiveSubtraction for PixInsight

Remove an unwanted signal from an astronomical image by subtracting a **model** of it, after matching the model to the image.

Many artefacts can be modelled by a separate tool: stars rendered from a catalog, a satellite trail, diffraction spikes, a gradient, camera banding. No model is exact, though. Brightness changes along a trail, a catalog flux is not the flux through your filter, a rendered PSF is slightly too narrow, a background model misses a term. Subtract such a model directly and its errors stay in the image.

AdaptiveSubtraction takes the image **A** and the model **B** and fits, in every window, a small convolution kernel *f* and an offset *b* by robust least squares:

```
A(x,y) ≈ (f ⋆ B)(x,y) + b(x,y)        output = A − f ⋆ B
```

The kernel absorbs errors in amplitude, profile width and sub-pixel position that vary slowly across the field. Only the matched model is subtracted, so sky, nebula and everything else B does not describe stays in the image. What can be removed is limited only by what can be modelled.

## Features

- Local scalar gain, or a 3×3 to 7×7 matching filter per window
- Robust fitting: L2, L2 with k-sigma rejection, or L1 (IRLS / Huber)
- Two modes: subtract the model only (default), or the model and the local background (high-pass)
- Ridge regularization toward the global fit for windows with little model signal
- Exclusion of saturated pixels from the fit
- Diagnostic outputs: matched model, gain map, offset map; console report of the fitted gain and shift

## Installation

1. Copy `AdaptiveSubtraction.js` into a scripts folder.
2. In PixInsight: **Script › Feature Scripts… › Add**, select the folder, **Done**.
3. Run it from **Script › BlackRig › AdaptiveSubtraction**.

Inputs: A and B linear, monochrome, same dimensions and registered; B contains only the signal to remove.

OR, for auto update:

The URL to use for the PixInsight scripts automatic upload:

https://raw.githubusercontent.com/erellaz/SatelliteTrailRemover/refs/heads/main/updates/  
Note 1: the url for PixInsight updates must have a trailing slash to work (if the url is copied into a forum or a web page, those editors may automatically drop the trailing slash).

Note 2: if you try to access the second url via a browser you get a 404 error, this is an expected behavior, the same as with all other PixInsight scripts installed or updated via url.

Note 3: a script that goes into Model Builder (so the script that integrates into WBPP) cannot be signed: Signing needs a #feature-id line, while the builder explicitly forbids to have one. So all Pipeline builder scripts will show a warning “no valid signature”. The interactive scripts, however, are signed with my developer ID.

1, 2 and 3 are well documented problems all PixInsight developers have to contend with. It is up to the PixInsight Development Team to do something about it. The alternative is to copy the scripts from the GitHub repo directly (first link), but then you lose the automatic updates functionality.

## Documentation

[`AdaptiveSubtraction_how_it_works.docx`](AdaptiveSubtraction_how_it_works.docx) is the user guide and technical description. It covers the quick start, recommended settings per use case, the method with its equations, the parameters, validation and limitations.

![ScreenShot](./AdaptiveSubtraction.png)

## Author and license

BlackRig (erellaz). License: MIT.
