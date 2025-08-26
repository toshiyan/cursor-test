module gridding_module
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use kb_kernel, only: kaiser_bessel, kaiser_beta_from_params, pi
  use util_fft,  only: next_pow_two, clamp_int, fftshift2d, ifftshift2d
  use fft_module, only: fft2d_inplace
  implicit none
  private
  public :: grid_polar_to_cartesian

contains

  subroutine grid_polar_to_cartesian(u_l_phi, l_vals, phi_vals, N_base, os, W, beta_in, &
                                     U_cart, image_out)
    complex(dp), intent(in)  :: u_l_phi(:,:)   ! [Nl, Nphi]
    real(dp),    intent(in)  :: l_vals(:)      ! [Nl]
    real(dp),    intent(in)  :: phi_vals(:)    ! [Nphi]
    integer,     intent(in)  :: N_base         ! target non-oversampled size (even)
    real(dp),    intent(in)  :: os             ! oversampling factor (e.g., 2.0)
    real(dp),    intent(in)  :: W              ! kernel width (grid units)
    real(dp),    intent(in)  :: beta_in        ! if <=0, compute from (W,os)
    complex(dp), intent(out) :: U_cart(:,:)    ! [N_base, N_base] deconvolved, fftshifted
    real(dp),    intent(out) :: image_out(:,:) ! [N_base, N_base] deconvolved image

    integer :: Nl, Nphi
    integer :: N_overs, center
    real(dp) :: lmax, scale
    complex(dp), allocatable :: Ugrid(:,:), Wgrid(:,:)
    complex(dp), allocatable :: kernel_grid(:,:)
    real(dp), allocatable :: apod(:,:)
    complex(dp), allocatable :: img(:,:)
    integer :: i_l, j_phi, ix, iy, ix0, ix1, iy0, iy1
    real(dp) :: l, phi, cphi, sphi, kx, ky, gx, gy, dx, dy
    real(dp) :: wx, wy
    real(dp) :: beta
    integer :: N_crop, x0, y0

    Nl = size(l_vals); Nphi = size(phi_vals)
    N_overs = next_pow_two(int(real(N_base,dp)*os))
    if (mod(N_overs,2) /= 0) stop 'N_overs must be even.'
    center = N_overs/2

    lmax = maxval(l_vals)
    scale = (real(center,dp) - W) / max(lmax, 1.0e-12_dp)

    if (beta_in > 0.0_dp) then
      beta = beta_in
    else
      beta = kaiser_beta_from_params(W, os)
    end if

    allocate(Ugrid(N_overs,N_overs)); Ugrid = cmplx(0.0_dp,0.0_dp,kind=dp)
    allocate(Wgrid(N_overs,N_overs)); Wgrid = cmplx(0.0_dp,0.0_dp,kind=dp)

    do j_phi = 1, Nphi
      phi = phi_vals(j_phi)
      cphi = cos(phi); sphi = sin(phi)
      do i_l = 1, Nl
        l = l_vals(i_l)
        kx = l*cphi
        ky = l*sphi
        gx = real(center,dp) + scale*kx
        gy = real(center,dp) + scale*ky
        ix0 = clamp_int(floor(gx - 0.5_dp*W), 1, N_overs)
        ix1 = clamp_int( ceiling(gx + 0.5_dp*W), 1, N_overs)
        iy0 = clamp_int(floor(gy - 0.5_dp*W), 1, N_overs)
        iy1 = clamp_int( ceiling(gy + 0.5_dp*W), 1, N_overs)
        do iy = iy0, iy1
          dy = abs(gy - real(iy,dp))
          wy = kaiser_bessel(dy, W, beta)
          if (wy == 0.0_dp) cycle
          do ix = ix0, ix1
            dx = abs(gx - real(ix,dp))
            wx = kaiser_bessel(dx, W, beta)
            if (wx == 0.0_dp) cycle
            Ugrid(ix,iy) = Ugrid(ix,iy) + (wx*wy) * (cmplx(l,0.0_dp,dp) * u_l_phi(i_l,j_phi))
            Wgrid(ix,iy) = Wgrid(ix,iy) + cmplx(wx*wy, 0.0_dp, dp)
          end do
        end do
      end do
    end do

    where (abs(Wgrid) > 0.0_dp)
      Ugrid = Ugrid / Wgrid
    elsewhere
      Ugrid = cmplx(0.0_dp, 0.0_dp, dp)
    end where

    allocate(kernel_grid(N_overs,N_overs)); kernel_grid = cmplx(0.0_dp,0.0_dp,dp)
    call build_kernel_grid(kernel_grid, W, beta)

    allocate(img(N_overs,N_overs))
    allocate(apod(N_overs,N_overs))

    call ifftshift2d(Ugrid)
    img = Ugrid
    call fft2d_inplace(img, .true.)

    call ifftshift2d(kernel_grid)
    call fft2d_inplace(kernel_grid, .true.)
    apod = real(kernel_grid, dp)

    apod = max(apod, 1.0e-8_dp)
    img = img / apod

    N_crop = N_base
    x0 = center - N_crop/2 + 1
    y0 = center - N_crop/2 + 1

    call extract_real_crop(img, image_out, x0, y0, N_crop)

    call fft2d_inplace(img, .false.)
    call fftshift2d(img)

    call extract_complex_crop(img, U_cart, x0, y0, N_crop)

    deallocate(Ugrid, Wgrid, kernel_grid, img, apod)
  end subroutine grid_polar_to_cartesian

  subroutine build_kernel_grid(K, W, beta)
    complex(dp), intent(inout) :: K(:,:)
    real(dp),    intent(in)    :: W, beta
    integer :: N, c, dx, dy, r
    real(dp) :: kx, ky
    N = size(K,1)
    c = N/2
    r = ceiling(0.5_dp*W)
    do dy = -r, r
      ky = kaiser_bessel(real(dy,dp), W, beta)
      do dx = -r, r
        kx = kaiser_bessel(real(dx,dp), W, beta)
        K(c+dx, c+dy) = cmplx(kx*ky, 0.0_dp, dp)
      end do
    end do
  end subroutine build_kernel_grid

  subroutine extract_real_crop(A, out, x0, y0, n)
    complex(dp), intent(in) :: A(:,:)
    real(dp),    intent(out):: out(:,:)
    integer, intent(in) :: x0, y0, n
    integer :: i, j
    do j = 1, n
      do i = 1, n
        out(i,j) = real(A(x0 + i - 1, y0 + j - 1), dp)
      end do
    end do
  end subroutine extract_real_crop

  subroutine extract_complex_crop(A, out, x0, y0, n)
    complex(dp), intent(in) :: A(:,:)
    complex(dp), intent(out):: out(:,:)
    integer, intent(in) :: x0, y0, n
    integer :: i, j
    do j = 1, n
      do i = 1, n
        out(i,j) = A(x0 + i - 1, y0 + j - 1)
      end do
    end do
  end subroutine extract_complex_crop

end module gridding_module