## Test environments
* local Windows install, R 4.5.1
* win-builder (devel and release)

## R CMD check results
0 errors | 0 warnings | 0 notes

## Resubmission
* Added \value tags to all exported methods documentation
* Fixed par() reset in vignette to use oldpar <- par() / par(oldpar) pattern

## Downstream dependencies
There are currently no downstream dependencies for this package.
