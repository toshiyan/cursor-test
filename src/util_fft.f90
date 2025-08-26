module util_fft
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: fftshift2d, ifftshift2d, next_pow_two, clamp_int

contains

  pure integer function next_pow_two(n) result(v)
    integer, intent(in) :: n
    v = 1
    do while (v < n)
      v = v * 2
    end do
  end function next_pow_two

  pure integer function clamp_int(x, a, b) result(r)
    integer, intent(in) :: x, a, b
    if (x < a) then
      r = a
    else if (x > b) then
      r = b
    else
      r = x
    end if
  end function clamp_int

  subroutine fftshift2d(A)
    complex(dp), intent(inout) :: A(:,:)
    integer :: nx, ny, hx, hy
    complex(dp), allocatable :: tmp(:,:)
    nx = size(A,1); ny = size(A,2)
    hx = nx/2; hy = ny/2
    allocate(tmp(hx,hy))
    tmp = A(1:hx,1:hy)
    A(1:hx,1:hy) = A(hx+1:nx,hy+1:ny)
    A(hx+1:nx,hy+1:ny) = tmp
    tmp = A(hx+1:nx,1:hy)
    A(hx+1:nx,1:hy) = A(1:hx,hy+1:ny)
    A(1:hx,hy+1:ny) = tmp
    deallocate(tmp)
  end subroutine fftshift2d

  subroutine ifftshift2d(A)
    complex(dp), intent(inout) :: A(:,:)
    call fftshift2d(A)
  end subroutine ifftshift2d

end module util_fft