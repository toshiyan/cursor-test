module fft_module
  use, intrinsic :: iso_fortran_env, only: dp => real64
  use kb_kernel, only: pi
  implicit none
  private
  public :: fft1d_inplace, fft2d_inplace

contains

  subroutine bit_reverse_permute(a)
    complex(dp), intent(inout) :: a(:)
    integer :: n, i, j, m
    complex(dp) :: tmp
    n = size(a)
    j = 1
    do i = 1, n
      if (i < j) then
        tmp = a(j); a(j) = a(i); a(i) = tmp
      end if
      m = n/2
      do while (m >= 1 .and. j > m)
        j = j - m
        m = m/2
      end do
      j = j + m
    end do
  end subroutine bit_reverse_permute

  subroutine fft1d_inplace(a, inverse)
    complex(dp), intent(inout) :: a(:)
    logical, intent(in) :: inverse
    integer :: n, m, k, j
    real(dp) :: theta
    complex(dp) :: wm, w, t, u
    n = size(a)
    call bit_reverse_permute(a)
    m = 2
    do while (m <= n)
      theta = 2.0_dp*pi/real(m,dp)
      if (inverse) theta = -theta
      wm = cmplx(cos(theta), sin(theta), kind=dp)
      do k = 1, n, m
        w = cmplx(1.0_dp, 0.0_dp, kind=dp)
        do j = 0, m/2 - 1
          t = w * a(k + j + m/2)
          u = a(k + j)
          a(k + j) = u + t
          a(k + j + m/2) = u - t
          w = w * wm
        end do
      end do
      m = m*2
    end do
    if (inverse) a = a / real(n, dp)
  end subroutine fft1d_inplace

  subroutine fft2d_inplace(A, inverse)
    complex(dp), intent(inout) :: A(:,:)
    logical, intent(in) :: inverse
    integer :: nx, ny, i, j
    complex(dp), allocatable :: col(:)
    nx = size(A,1); ny = size(A,2)
    do i = 1, nx
      call fft1d_inplace(A(i,1:ny), inverse)
    end do
    allocate(col(nx))
    do j = 1, ny
      col = A(1:nx,j)
      call fft1d_inplace(col, inverse)
      A(1:nx,j) = col
    end do
    deallocate(col)
  end subroutine fft2d_inplace

end module fft_module