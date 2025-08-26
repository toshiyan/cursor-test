program demo_gridding
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use gridding_module, only: grid_polar_to_cartesian
  use kb_kernel, only: kaiser_beta_from_params
  implicit none

  integer, parameter :: Nl = 128, Nphi = 256
  integer, parameter :: N_base = 128
  real(dp), parameter :: os = 2.0_dp
  real(dp), parameter :: W = 4.0_dp
  real(dp) :: beta

  real(dp) :: l_vals(Nl), phi_vals(Nphi)
  complex(dp) :: u_l_phi(Nl,Nphi)
  complex(dp) :: U_cart(N_base,N_base)
  real(dp)    :: image(N_base,N_base)

  integer :: i, j
  real(dp) :: lmax, sigma, l, phi

  lmax = 0.5_dp
  do i = 1, Nl
    l_vals(i) = lmax * real(i-1,dp) / real(Nl-1,dp)
  end do
  do j = 1, Nphi
    phi_vals(j) = 2.0_dp*acos(-1.0_dp)*real(j-1,dp)/real(Nphi,dp)
  end do

  sigma = 0.15_dp
  do j = 1, Nphi
    phi = phi_vals(j)
    do i = 1, Nl
      l = l_vals(i)
      u_l_phi(i,j) = exp( - (l/sigma)**2 )
    end do
  end do

  beta = kaiser_beta_from_params(W, os)
  call grid_polar_to_cartesian(u_l_phi, l_vals, phi_vals, N_base, os, W, beta, U_cart, image)

  call write_binary('image.bin', image)
  call write_binary_complex('U_cart.bin', U_cart)

contains

  subroutine write_binary(fname, A)
    character(len=*), intent(in) :: fname
    real(dp), intent(in) :: A(:,:)
    open(unit=10, file=fname, status='replace', access='stream', form='unformatted', action='write')
    write(10) A
    close(10)
  end subroutine write_binary

  subroutine write_binary_complex(fname, A)
    character(len=*), intent(in) :: fname
    complex(dp), intent(in) :: A(:,:)
    open(unit=11, file=fname, status='replace', access='stream', form='unformatted', action='write')
    write(11) A
    close(11)
  end subroutine write_binary_complex

end program demo_gridding