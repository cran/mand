# mand 3.1

## Basis representation and reconstruction in Ver. 3.1

- Preserved the original `rbfunc()` argument names, order, and default
  behavior. New options are supplied through the trailing `...`.
- Added the formally supported `current + compact` backend using compact
  format version 2.
- Added compact backends to `basisprod()`, `rec()`, and `multirec()`.
- Added direct compact-basis construction and batched reconstruction of
  multiple components.
- Retained `basis = "current"` and `storage = "legacy"` as the defaults.
- Added `wendland_c2 + compact` as an experimental basis. Its internal
  experimental support multiplier is 1.5.
- Added `bspline_linear + compact` as an experimental basis.
- Kept operator and sparse storage outside the Ver. 3.1 public API.

# mand 3.1 (development)

* Added experimental compact basis storage for rbfunc().
* Added Wendland C2 and linear B-spline basis options.
* Added direct-accumulation reconstruction for rec().
* Added multi-component reconstruction for compact bases in multirec().
* Legacy current-basis behavior remains the default.
* Optimized direct compact and preallocated linear B-spline constructors.

# mand 3.0

## Compatibility

* Preserved the public function names and formal arguments used in
  mand 2.0 and in the accompanying book vignettes.
* Added regression tests for the public API and book vignette usage.
* Restored documentation for the 12 public functions and retained
  documentation for the package data sets.

## Dependency changes

* Removed the dependency on 'imager'.
* Reimplemented sizechange() using base R interpolation while preserving
  its published function interface.
* Moved 'caret' and 'mnormt' to optional dependencies and added
  informative checks when their functionality is requested.
* Added 'msma' as a suggested package for examples and vignettes.

## Visualization

* Replaced the previous heat-style color helper with an independent
  internal palette implemented using grDevices::colorRampPalette().
* Kept the palette helper internal and outside the public API.

## Documentation and testing

* Migrated public function documentation and NAMESPACE generation to
  roxygen2.
* Added conditional execution of examples requiring 'msma'.
* Added automated tests for public API compatibility, optional
  dependencies, image resizing, and internal color palette behavior.
* Verified successful rebuilding of all seven package vignettes.

## CRAN preparation

* Added explicit imports for functions from 'graphics', 'grDevices',
  and 'stats'.
* Declared a minimum R version of 3.5.0 for version 3 serialized data.
* Updated package metadata for the mand 3.0 book-compatible release.
