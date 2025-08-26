module kb_kernel
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: kaiser_bessel, kaiser_beta_from_params, i0_modified, pi

  real(dp), parameter :: pi = acos(-1.0_dp)

contains

  pure real(dp) function i0_modified(x) result(val)
    real(dp), intent(in) :: x
    real(dp) :: ax, y
    if (abs(x) < 3.75_dp) then
      y = (x/3.75_dp)**2
      val = 1.0_dp + y*(3.5156229_dp + y*(3.0899424_dp + y*(1.2067492_dp + y*(0.2659732_dp + y*(0.0360768_dp + y*0.0045813_dp)))))
    else
      ax = abs(x)
      y = 3.75_dp/ax
      val = exp(ax)/sqrt(ax) * ( &
     & 0.39894228_dp + y*(0.01328592_dp + y*(0.00225319_dp + y*( &
     & -0.00157565_dp + y*(0.00916281_dp + y*(-0.02057706_dp + y*( &
     &  0.02635537_dp + y*(-0.01647633_dp + y*0.00392377_dp))))))))
    end if
  end function i0_modified

  pure real(dp) function kaiser_bessel(x, W, beta) result(val)
    real(dp), intent(in) :: x, W, beta
    real(dp) :: t
    if (abs(x) > 0.5_dp*W) then
      val = 0.0_dp
    else
      t = sqrt(max(0.0_dp, 1.0_dp - (2.0_dp*x/W)**2))
      val = i0_modified(beta*t) / i0_modified(beta)
    end if
  end function kaiser_bessel

  pure real(dp) function kaiser_beta_from_params(W, os) result(beta)
    real(dp), intent(in) :: W, os
    real(dp) :: arg
    arg = max(0.0_dp, (pi*W/os)**2 * (os - 0.5_dp)**2 - 0.8_dp)
    beta = pi*sqrt(arg)
  end function kaiser_beta_from_params

end module kb_kernel