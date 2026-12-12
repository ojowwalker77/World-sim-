! Writes the continuum tables that LBLRTM's contnm.f90 initialises in its
! BLOCK DATA units, read back from the compiled COMMON blocks.
program dump_contnm
  implicit real*8 (v)
  common /fco2/ v1a,v2a,dva,npta,fco2(5003)
  common /n2rt296/ v1b,v2b,dvb,nptb,c296(73),sf296(73)
  common /n2rt220/ v1c,v2c,dvc,nptc,c220(73),sf220(73)
  common /n2_f/ v1d,v2d,dvd,nptd,xn2_272(228),xn2_228(228),a_h2o(228)
  common /n2_f1/ v1e,v2e,dve,npte,xn2ov(191)
  common /o3chap/ v1f,v2f,dvf,nptf,ox(3150),oy(3150),oz(3150)
  common /o3hh0/ v1g,v2g,dvg,nptg,hh0(2687)
  common /o3hh1/ v1h,v2h,dvh,npth,hh1(2687)
  common /o3hh2/ v1i,v2i,dvi,npti,hh2(2687)
  common /o3huv/ v1j,v2j,dvj,nptj,huv(133)
  common /o2_f/ v1k,v2k,dvk,nptk,xo2(103),xo2t(103)
  common /o2inf1_mate/ v1l,v2l,dvl,nptl,o2inf1(483)
  common /o2inf3_aband/ v1m,v2m,dvm,nptm,o2inf3(261)
  common /o2_o2_vis/ v1n,v2n,dvn,nptn,o2vis(1474)
  common /o2_fuv/ v1o,v2o,dvo,npto,o2fuv(1512)
  call put('co2_frnco2', v1a,v2a,dva,npta, fco2, fco2, fco2, 1)
  call put('n2_rot_296', v1b,v2b,dvb,nptb, c296, sf296, sf296, 2)
  call put('n2_rot_220', v1c,v2c,dvc,nptc, c220, sf220, sf220, 2)
  call put('n2_fundamental', v1d,v2d,dvd,nptd, xn2_272, xn2_228, a_h2o, 3)
  call put('n2_overtone', v1e,v2e,dve,npte, xn2ov, xn2ov, xn2ov, 1)
  call put('o3_chappuis', v1f,v2f,dvf,nptf, ox, oy, oz, 3)
  call put('o3_hartley_huggins_0', v1g,v2g,dvg,nptg, hh0, hh0, hh0, 1)
  call put('o3_hartley_huggins_1', v1h,v2h,dvh,npth, hh1, hh1, hh1, 1)
  call put('o3_hartley_huggins_2', v1i,v2i,dvi,npti, hh2, hh2, hh2, 1)
  call put('o3_hartley_huggins_uv', v1j,v2j,dvj,nptj, huv, huv, huv, 1)
  call put('o2_fundamental', v1k,v2k,dvk,nptk, xo2, xo2t, xo2t, 2)
  call put('o2_1p27um', v1l,v2l,dvl,nptl, o2inf1, o2inf1, o2inf1, 1)
  call put('o2_a_band', v1m,v2m,dvm,nptm, o2inf3, o2inf3, o2inf3, 1)
  call put('o2_visible', v1n,v2n,dvn,nptn, o2vis, o2vis, o2vis, 1)
  call put('o2_far_uv', v1o,v2o,dvo,npto, o2fuv, o2fuv, o2fuv, 1)
contains
  subroutine put(name, v1, v2, dv, n, a, b, c, ncol)
    character(*) :: name
    real*8 :: v1, v2, dv, a(*), b(*), c(*)
    integer :: n, ncol, i
    write(*,'(a,1x,a,3es25.16e3,i8,i3)') 'table', name, v1, v2, dv, n, ncol
    do i = 1, n
      select case (ncol)
      case (1); write(*,'(es25.16e3)') a(i)
      case (2); write(*,'(2es25.16e3)') a(i), b(i)
      case (3); write(*,'(3es25.16e3)') a(i), b(i), c(i)
      end select
    end do
  end subroutine
end program
