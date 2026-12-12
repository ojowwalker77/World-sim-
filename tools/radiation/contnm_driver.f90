! Oracle driver for worldsim-radiation's port of the LBLRTM continua:
! reads "p_hPa T_K w1..w7 wbroad xco2c xo3cn xo2cn xn2cn v1 v2 dv" per line
! (amounts in molecules cm-2, wk(1..7) = H2O CO2 O3 N2O CO CH4 O2) and
! writes the continuum optical depth from CONTNM(JRAD=1) on the grid, with
! the water-vapour continuum and Rayleigh scattering switched off.
program contnm_driver
  use lblparams, only: n_absrb, ipts
  implicit real*8 (v)
  common /absorb/ v1abs,v2abs,dvabs,nptabs,absrb(n_absrb)
  common /filhdr/ xid(10),secant,pave,tave,hmolid(60),xaltz(4), &
       wk(60),pzl,pzu,tzl,tzu,wbroad,dv ,v1 ,v2 ,tbound, &
       emisiv,fscdid(17),nmol,layer ,yi1,yid(10),lstwdf
  common /cntscl/ xself,xfrgn,xco2c,xo3cn,xo2cn,xn2cn,xrayl
  common /cderiv/ icflg,iuf,v1absc,v2absc,dvabsc,nptabsc,delt_pert, &
       dqh2oc(ipts),dth2oc(ipts),duh2o
  common /closure/ frgnx,mt_version
  common /ifil/ ird,ipr,ipu,nopr,nfhdrf,nphdrf,nfhdrl,nphdrl, &
       nlngth,kfile,kpanel,linfil,nfile,iafil,iexfil,nltefl,lnfil4,lngth4
  character*8 xid, hmolid, yid
  real*8 secant, xaltz
  character frgnx
  character*45 mt_version
  real*8 p, t, w(7), wb, f(4), a1, a2, ad
  integer i, ios
  icflg = -999
  frgnx = '0'
  ipr = 6
  do
    read(*,*,iostat=ios) p, t, w, wb, f, a1, a2, ad
    if (ios /= 0) exit
    pave = p; tave = t
    wk = 0; wk(1:7) = w; wbroad = wb; nmol = 7
    fscdid = 0
    xself = 0; xfrgn = 0; xco2c = f(1); xo3cn = f(2); xo2cn = f(3); xn2cn = f(4); xrayl = 0
    v1abs = a1; v2abs = a2; dvabs = ad
    nptabs = nint((a2 - a1)/ad) + 1
    v1 = a1; v2 = a2
    absrb = 0
    call contnm(1)
    write(*,'(a,14es24.16)') '# case', p, t, w, wb, f
    do i = 1, nptabs
      write(*,'(2es24.16)') v1abs + dvabs*(i-1), absrb(i)
    end do
  end do
end program
