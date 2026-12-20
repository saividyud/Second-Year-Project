      PROGRAM sse_cl_metisse
c-------------------------------------------------------------c
c
c     Experimental METISSE-backed version of the OSPE helper.
c     The goal is to preserve the stdout contract of SSE/sse_cl:
c
c       line 1  : number of type-change discontinuities
c       next N  : times of those discontinuities [Myr]
c       header  : SSE-style column labels
c       rows    : Time, type, Mo, Mt, logL, logR, logTeff, Mc,
c                 Menv, epoch, spin
c
c     Required units for OSPE compatibility:
c
c       Tev, discontinuity times, epoch : Myr
c       type                            : Hurley/BSE stellar type code
c       Mo, Mt, Mc, Menv                : Msun
c       log10(L)                        : log10(L/Lsun)
c       log10(R)                        : log10(R/Rsun)
c       log10(Teff)                     : log10(Teff/K)
c       spin                            : ospin in rad/yr
c
c     This program is intentionally scaffolded inside the experimental
c     workspace only.
c
c-------------------------------------------------------------c
      implicit none
      include 'const_bse.h'

      integer kw,j,k
      integer narg, nbreaks
      real*8 mass, mt, z, zpars(20)
      real*8 epoch, tms, tphys, tphysf, dtp
      real*8 r, lum, ospin
      real*8 mc, rc, menv, renv
      character*32 argname
      character*64 zenv
      character*50 text1, text2, text3
      integer zlen, zstatus

      narg = command_argument_count()
      if (narg .ne. 1) stop "Wrong number of arguments"

      call get_command_argument(1,argname)
      read(argname,*) mass

      if (mass.le.0.d0) stop "Mass must be positive"
      if (mass.lt.0.1d0) then
         error stop 'mass < 0.1 unsupported'
      endif

c     fixed first-stage choices, mirroring current SSE helper behavior
      z = 0.02d0
      zenv = ' '
      zlen = 0
      zstatus = 1
      call get_environment_variable('OSPE_STELLAR_Z',zenv,
     &     length=zlen,status=zstatus)
      if (zstatus.eq.0 .and. zlen.gt.0) read(zenv(1:zlen),*) z
      tphysf = 13800.d0
      neta = 0.5d0
      bwind = 0.d0
      hewind = 0.5d0
      sigma = 190.d0
      ifflag = 0
      wdflag = 1
      bhflag = 0
      nsflag = 1
      mxns = 3.d0
      pts1 = 0.001d0
      pts2 = 0.01d0
      pts3 = 0.02d0
      idum = -3453
      sse_flag = 1

      call initialize_front_end('SSE')
      call zcnsts(z,zpars)
      if(idum.gt.0) idum = -idum

      mt = mass
      kw = 1
      tphys = 0.d0
      epoch = 0.d0
      ospin = 0.d0
      dtp = 0.d0

      call evolv1(kw,mass,mt,r,lum,mc,rc,menv,renv,ospin,
     &            epoch,tms,tphys,tphysf,dtp,z,zpars)

c     count phase changes exactly as current sse_cl does
      j = 2
      nbreaks = 0
      do while (scm(j,1).ge.0.0)
         if (scm(j,2) .ne. scm(j-1,2)) nbreaks = nbreaks + 1
         j = j + 1
      enddo
      write(*,*) nbreaks

      j = 2
      do while (scm(j,1).ge.0.0)
         if (scm(j,2) .ne. scm(j-1,2)) write(*,*) scm(j,1)
         j = j + 1
      enddo

      text1 = ' Tev(Myr)    type      Mo        Mt      log10(L) '
      text2 = ' log10(R) log10(Teff)  Mc        Menv     '
      text3 = ' epoch      spin'
      write(*,'(a,a,a)') text1,text2,text3

      j = 0
 30   j = j + 1
      if(scm(j,1).lt.0.0) then
         scm(j-1,1) = scm(j,1)
         j = j - 1
      endif
      if(scm(j,1).ge.0.0) then
         write(*,99)(scm(j,k),k=1,8),scm(j,10),scm(j,12),scm(j,13)
         goto 30
      endif

 99   format(8f10.4,1p,e12.4,0p,f12.4,1p,e12.4)
      stop
      end
