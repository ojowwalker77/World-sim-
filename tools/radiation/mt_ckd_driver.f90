program drv
  use mt_ckd_h2o, only: mt_ckd_h2o_absco
  implicit none
  real :: p, t, vmr, dv
  double precision :: v1, v2
  real, allocatable :: s(:), f(:)
  integer :: n, i, ios
  character(len=60) :: ver
  do
    read(*,*,iostat=ios) p, t, vmr, v1, v2, dv
    if (ios /= 0) exit
    n = nint((v2-v1)/dv) + 1
    allocate(s(n), f(n)); s = 0; f = 0
    call mt_ckd_h2o_absco(p, t, vmr, v1, v2, dv, s, f, 'N', .true., ver)
    write(*,'(a,4es24.16)') '# case', p, t, vmr, dv
    do i = 1, n
      write(*,'(3es24.16)') v1 + dv*(i-1), s(i), f(i)
    end do
    deallocate(s, f)
  end do
end program
