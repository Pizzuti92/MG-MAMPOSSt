c***********************************************************************
c     Interface of MG-MAMPOSSt for Python: see pymamposst.py
c
c     The routines of MAM.f exchange data with COMMON blocks. Here ALL
c     the variables used by the likelihood are set at each call, so that
c     different data-sets and models can be alternated freely. For the
c     same reason these routines cannot run in more threads of the same
c     process (separate processes are fine).
c***********************************************************************
!> \ingroup MAM
!> @brief Set the COMMON blocks from the arrays given by Python.
!> @param[in] iop INTEGER*4 array(20), options: 1 `kmp`, 2 `kani`,
!!   3 `knfit`, 4 `nrc`, 5 `kbsp`, 6 `kbcg`, 7 `kbary`, 8 `kalpha`,
!!   9 `ifreeBeta`, 10 `kanbcg`, 11 `nhone`
!> @param[in] rop REAL*8 array(30), fixed quantities: 1 `h0`,
!!   2 `Omegam`, 3 `Olam`, 4 `za`, 5 `al`, 6 `rcut`, 7 `eim`,
!!   8 `xlumbcg`, 9 `rabcg`, 10 `rho0gas`, 11 `rsgas`, 12 `rhostar`,
!!   13 `rstar`, 14 `rho0gas2`, 15 `rsgas2`, 16 `betag1`, 17 `betag2`
!> @param[in] par REAL*8 array(11), parameters: 1 `r200`, 2 `rs`,
!!   3 `rc`, 4 `cbe`, 5 `cbe0`, 6 `rbeta`, 7 `tmass` (A1),
!!   8 `screen` (A2), 9 `dA3` (A3), 10 `rjaf`, 11 `xmstar`
      subroutine pysetup(iop,rop,par)
      implicit real*8 (a-h,o-z)
      implicit integer*4 (i-n)
      dimension iop(20),rop(30),par(11)
      include 'paramsoptS.i'

      kmp=iop(1)
      kani=iop(2)
      knfit=iop(3)
      nrc=iop(4)
      kbsp=iop(5)
      kbcg=iop(6)
      kbary=iop(7)
      kalpha=iop(8)
      ifreeBeta=iop(9)
      kanbcg=iop(10)
      nhone=iop(11)
      kmody=0
      if (kmp.eq.9.or.kmp.eq.11.or.kmp.eq.12.or.kmp.eq.15.or.
     &    kmp.eq.16) kmody=1

      h0=rop(1)
      Omegam=rop(2)
      Olam=rop(3)
      za=rop(4)
      al=rop(5)
      rcut=rop(6)
      eim=rop(7)
      xlumbcg=rop(8)
      rabcg=rop(9)
      rho0gas=rop(10)
      rsgas=rop(11)
      rhostar=rop(12)
      rstar=rop(13)
      rho0gas2=rop(14)
      rsgas2=rop(15)
      betag1=rop(16)
      betag2=rop(17)
c     here the baryons are given for each call: no internal uncertainty
      srhoga=0.d0
      srsga=0.d0
      srhost=0.d0
      srstar=0.d0
      srhoga2=0.d0
      srsga2=0.d0
      call setbaryons()

c     constants, as in gomamposstoptS.f
      alimi=0.0001d0
      ahm=-0.15d0
      bhm=-0.192d0
      ncutof=1
      nhs=1
      aQ=1.d0/6.d0
      rtbcg=20.d0
      kintd=0
      kgas=0
      kdbcg=0
      kfs2=0
      xscCH=0.d0

      r200=par(1)
      rs=par(2)
      rc=par(3)
      cbe=par(4)
      cbe0=par(5)
      rbeta=par(6)
      tmass=par(7)
      screen=par(8)
      dA3=par(9)
      rjaf=par(10)
      xmstar=par(11)
      v200=10.d0*h0*dsqrt(Omegam*(1.d0+za)**3+Olam)*r200
      return
      end

c***********************************************************************
!> \ingroup MAM
!> @brief Value of -log(L) of one data-set, called by Python.
!> @details It is the same quantity computed by mamposst() for each
!! point of the chain, without priors and lensing.
!> @param[in] iop INTEGER*4 array(20), options, see pysetup()
!> @param[in] rop REAL*8 array(30), fixed quantities, see pysetup()
!> @param[in] par REAL*8 array(11), parameters, see pysetup()
!> @param[in] n INTEGER*4, number of galaxies, not more than 25000
!> @param[in] rg REAL*8 array(n), projected radii [Mpc]
!> @param[in] vg REAL*8 array(n), rest-frame velocities [km/s]
!> @param[in] eg REAL*8 array(n), errors on the velocities [km/s]
!> @param[in] wg REAL*8 array(n), weights
!> @param[in] nb INTEGER*4, number of points of the velocity dispersion
!!   profile of the BCG, 0 to exclude it
!> @param[in] rb REAL*8 array(nb), projected radii of the BCG [Mpc]
!> @param[in] sb REAL*8 array(nb), velocity dispersion [km/s]
!> @param[in] eb REAL*8 array(nb), error on the dispersion [km/s]
!> @param[out] fkin REAL*8, -log(L) of the galaxies
!> @param[out] fbcg REAL*8, -log(L) of the BCG
      subroutine pylike(iop,rop,par,n,rg,vg,eg,wg,nb,rb,sb,eb,
     &   fkin,fbcg) bind(C,name='mam_like')
      implicit real*8 (a-h,o-z)
      implicit integer*4 (i-n)
      dimension iop(20),rop(30),par(11)
      dimension rg(n),vg(n),eg(n),wg(n),rb(*),sb(*),eb(*),xfv(2)
      include 'paramsoptS.i'
      include 'datarv.i'
      include 'datavdp.i'

      call pysetup(iop,rop,par)
      nga=n
      rlow=rg(1)
      rup=rg(1)
      do j=1,n
         r(j)=rg(j)
         v(j)=vg(j)
         e(j)=eg(j)
         w(j)=wg(j)
         rlow=min(rlow,rg(j))
         rup=max(rup,rg(j))
      enddo
      rlowin=rlow
      rupin=rup

      xfv(1)=rs
      xfv(2)=cbe
      call setscreen()
      call vmaxlik(2,xfv,fkin)

      fbcg=0.d0
      kbdt=0
      if (nb.gt.0) then
         kbdt=1
         nbcg=nb
         do j=1,nb
            rbcg(j)=rb(j)
            sbcg(j)=sb(j)
            esbcg(j)=eb(j)
         enddo
         call vdplik(fbcg)
      endif
      return
      end

c***********************************************************************
!> \ingroup MAM
!> @brief Total (effective) mass profile, called by Python.
!> @param[in] iop INTEGER*4 array(20), options, see pysetup()
!> @param[in] rop REAL*8 array(30), fixed quantities, see pysetup()
!> @param[in] par REAL*8 array(11), parameters, see pysetup()
!> @param[in] n INTEGER*4, number of radii
!> @param[in] x REAL*8 array(n), radii [Mpc]
!> @param[out] xm REAL*8 array(n), mass inside x [solar masses]
      subroutine pymass(iop,rop,par,n,x,xm) bind(C,name='mam_mass')
      implicit real*8 (a-h,o-z)
      implicit integer*4 (i-n)
      dimension iop(20),rop(30),par(11),x(n),xm(n)
      call pysetup(iop,rop,par)
      call setscreen()
      do i=1,n
         xm(i)=fmass(x(i))
      enddo
      return
      end

c***********************************************************************
!> \ingroup UTIL
!> @brief Robust mean and dispersion, called by Python: see robusti().
!> @param[in] n INTEGER*4, number of values, not more than 25000
!> @param[in] x REAL*8 array(n), values
!> @param[out] c REAL*8, central location
!> @param[out] s REAL*8, spread
      subroutine pyrobust(n,x,c,s) bind(C,name='mam_robust')
      implicit real*8 (a-h,o-z)
      implicit integer*4 (i-n)
      dimension x(n)
      call robusti(x,n,1,c,s)
      return
      end
