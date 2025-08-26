### Gridding from polar u(l,phi) to Cartesian U(lx,ly) with Kaiser–Bessel and FFT

- Build:
```bash
make
```

- Run:
```bash
./gridding_demo
```

This demo:
- Generates synthetic polar data `u(l,phi)` (radial Gaussian).
- Grids to an oversampled Cartesian k-space using a Kaiser–Bessel kernel.
- IFFT to image space, numerically deapodizes (divides by the kernel's image response), and crops.
- FFT back to get deconvolved Cartesian `U(lx,ly)`.

Outputs:
- `image.bin`: real64 array of shape (N_base, N_base)
- `U_cart.bin`: complex128 array of shape (N_base, N_base), fftshifted (DC at center)

Parameters in `main.f90`:
- `N_base`: final image/k-space size (even)
- `os`: oversampling factor (e.g., 2.0)
- `W`: Kaiser–Bessel kernel width (grid units)
- `beta`: computed via `kaiser_beta_from_params(W, os)`

Notes:
- Density compensation uses a simple polar rule `weight = l`.
- FFT is a self-contained radix-2 implementation; sizes are rounded up to the next power of two of `os*N_base`.
- Deapodization is numerical: IFFT of a centered separable KB kernel sampled on the grid support.
