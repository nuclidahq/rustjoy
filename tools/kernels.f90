! The results of the small numeric routines of NJOY2016 for given inputs, for
! the unit tests of rustjoy (src/rustjoy/kernels.rs). tools/kernels.sh builds
! this with the NJOY2016 modules and writes src/rustjoy/kernels.txt.
!
! Each routine gets n sets of inputs from a generator that rustjoy also has.
! All bits of all results go into one number, which is printed.
module sets
   use locale
   use,intrinsic::iso_fortran_env,only:int64
   implicit none
   integer(int64)::state,h
   integer::n=2000
contains
   subroutine begin
      state=20160101_int64
      h=1469598103934665603_int64
   end subroutine begin

   ! a number from 0 to 1 (not 1)
   real(kr) function u()
      state=state*6364136223846793005_int64+1442695040888963407_int64
      u=scale(real(ishft(state,-11),kr),-53)
   end function u

   ! a number from a to b
   real(kr) function flat(a,b)
      real(kr),intent(in)::a,b
      flat=a+(b-a)*u()
   end function flat

   ! an integer from i to j
   integer function pick(i,j)
      integer,intent(in)::i,j
      pick=i+int(u()*(j-i+1))
   end function pick

   ! a number with a power of 2 from i to j
   real(kr) function mag(i,j)
      integer,intent(in)::i,j
      integer::k
      k=pick(i,j)
      mag=scale(1+u(),k)
   end function mag

   ! add a result
   subroutine put(x)
      real(kr),intent(in)::x
      h=ieor(h,transfer(x,h))*1099511628211_int64
      h=ieor(h,ishft(h,-29))
   end subroutine put

   subroutine puts(x)
      real(kr),intent(in)::x(:)
      integer::i
      do i=1,size(x)
         call put(x(i))
      enddo
   end subroutine puts

   subroutine finish(name)
      character(*),intent(in)::name
      write(*,'(a,1x,i0,1x,z16.16)') name,n,h
   end subroutine finish
end module sets

program kernels
   use sets
   implicit none
   call mathm_routines
   call util_routines
   call endf_routines
   call broadr_routines
   call reconr_routines
   call heatr_routines
   call thermr_routines
   call unresr_routines
   call purr_routines
   call leapr_routines
   call groupr_routines
   call errorr_routines
   call acecm_routines
   call samm_routines
contains

subroutine mathm_routines
   use mathm
   real(kr)::p(21),x,a
   integer::i,m
   call begin
   do i=1,n
      m=pick(0,20)
      x=flat(-1._kr,1._kr)
      p=0
      call legndr(x,p,m)
      call puts(p(1:m+1))
   enddo
   call finish('mathm.legndr')
   call begin
   do i=1,n
      call put(e1(mag(-12,6)))
   enddo
   call finish('mathm.e1')
   call begin
   do i=1,n
      a=flat(0.5_kr,3._kr)
      x=mag(-8,5)
      call put(gami(a,x))
   enddo
   call finish('mathm.gami')
   call begin
   do i=1,n
      call put(erfc(flat(-7._kr,27._kr)))
   enddo
   call finish('mathm.erfc')
end subroutine mathm_routines

subroutine util_routines
   use util
   real(kr)::x
   integer::i,j,k
   call begin
   do i=1,n
      x=mag(-60,60)
      j=pick(1,9)
      k=pick(-1,1)
      call put(sigfig(x,j,k))
   enddo
   call finish('util.sigfig')
end subroutine util_routines

subroutine endf_routines
   use endf
   real(kr)::x1,x2,y1,y2,x,y,a,b
   integer::i,k
   call begin
   do i=1,n
      x1=mag(-10,20)
      x2=x1*flat(1._kr,3._kr)
      y1=mag(-20,10)
      y2=mag(-20,10)
      x=flat(x1,x2)
      k=pick(1,5)
      call terp1(x1,y1,x2,y2,x,y,k)
      call put(y)
   enddo
   call finish('endf.terp1')
   call begin
   do i=1,n
      x1=mag(-10,20)
      x2=x1*flat(1._kr,3._kr)
      y1=mag(-20,10)
      y2=mag(-20,10)
      a=flat(x1,x2)
      b=flat(a,x2)
      k=pick(1,5)
      call put(gral(x1,y1,x2,y2,a,b,k))
   enddo
   call finish('endf.gral')
end subroutine endf_routines

subroutine broadr_routines
   use broadm
   real(kr)::a,b
   integer::i,k
   call begin
   do i=1,n
      k=pick(0,4)
      a=flat(-5._kr,5._kr)
      b=a+mag(-30,-4)
      call put(hnabb(k,a,b))
   enddo
   call finish('broadr.hnabb')
end subroutine broadr_routines

subroutine reconr_routines
   use reconm
   real(kr)::rho,rhoc,a,b,c,d,s,p
   integer::i,l,mu,nu,la,id
   call begin
   do i=1,n
      l=pick(0,4)
      rho=mag(-20,3)
      s=0
      p=0
      call facts(l,rho,s,p)
      call put(s)
      call put(p)
   enddo
   call finish('reconr.facts')
   call begin
   do i=1,n
      l=pick(0,4)
      rho=mag(-20,3)
      call facphi(l,rho,p)
      call put(p)
   enddo
   call finish('reconr.facphi')
   call begin
   do i=1,n
      l=pick(0,2)
      rho=mag(-12,3)
      rhoc=rho*flat(0.5_kr,2._kr)
      a=pick(1,2)
      call unfac(l,rho,rhoc,a,s,p)
      call put(s)
      call put(p)
   enddo
   call finish('reconr.unfac')
   call begin
   do i=1,n
      a=mag(-20,2)
      b=mag(-20,2)
      c=mag(-10,2)
      d=mag(-10,2)
      mu=pick(1,4)
      nu=pick(1,4)
      la=pick(1,4)
      id=pick(1,3)
      if (pick(0,1).eq.0) b=0
      if (pick(0,1).eq.0) d=0
      call gnrl(a,b,c,mu,nu,la,s,d,id)
      call put(s)
   enddo
   call finish('reconr.gnrl')
   call begin
   do i=1,n
      a=flat(-12._kr,12._kr)
      b=mag(-20,3)
      call w(a,b,s,p)
      call put(s)
      call put(p)
   enddo
   call finish('reconr.w')
end subroutine reconr_routines

subroutine heatr_routines
   use heatm
   integer,parameter::targets(4)=(/6012,26056,40090,92238/)
   integer,parameter::particles(4)=(/1,1001,2004,1002/)
   real(kr)::e,z,a
   integer::i,j,k,l
   call begin
   do i=1,n
      z=pick(1,95)
      a=z*flat(2._kr,2.6_kr)
      e=mag(0,24)
      break=25
      call put(df(0._kr,z,a,z,a))
      call put(df(e,z,a,z,a))
   enddo
   call finish('heatr.df')
   call begin
   do i=1,n
      e=mag(10,24)
      z=flat(0._kr,1._kr)*e
      a=mag(12,20)
      call put(sed(e,z,a,flat(0._kr,1._kr)*e))
   enddo
   call finish('heatr.sed')
   call begin
   do i=1,n
      j=particles(pick(1,4))
      k=particles(pick(1,4))
      l=targets(pick(1,4))
      e=mag(16,23)
      a=mag(12,22)
      call put(bacha(j,k,l,e,a))
   enddo
   call finish('heatr.bacha')
end subroutine heatr_routines

subroutine thermr_routines
   use thermm
   real(kr)::x(12),y(12),a
   integer::i,j,k,l,m
   call begin
   do i=1,n
      m=pick(5,12)
      x(1)=mag(-10,0)
      y(1)=mag(-10,4)
      do j=2,m
         x(j)=x(j-1)*flat(1.01_kr,2._kr)
         y(j)=mag(-10,4)
      enddo
      a=flat(x(1),x(m))
      call put(terp(x,y,m,a,pick(2,5)))
   enddo
   call finish('thermr.terp')
   call begin
   do i=1,n
      m=pick(1,3)
      j=pick(0,9)
      k=pick(0,9)
      l=pick(0,20)
      call put(form(m,j,k,l))
   enddo
   call finish('thermr.form')
end subroutine thermr_routines

subroutine unresr_routines
   use unresm
   real(kr)::a,b,s,p
   integer::i,l
   call begin
   do i=1,n
      l=pick(0,2)
      a=mag(-12,3)
      b=a*flat(0.5_kr,2._kr)
      call uunfac(l,a,b,real(pick(1,2),kr),s,p)
      call put(s)
      call put(p)
   enddo
   call finish('unresr.uunfac')
   call begin
   do i=1,n
      a=flat(-12._kr,12._kr)
      b=mag(-20,3)
      call uw(a,b,s,p)
      call put(s)
      call put(p)
   enddo
   call finish('unresr.uw')
end subroutine unresr_routines

subroutine purr_routines
   use purm
   real(kr)::a,b,s,p,x(300)
   integer::i,j,k,l
   call begin
   do i=1,n
      l=pick(0,2)
      a=mag(-12,3)
      b=a*flat(0.5_kr,2._kr)
      call unfac2(l,a,b,real(pick(1,2),kr),s,p)
      call put(s)
      call put(p)
   enddo
   call finish('purr.unfac2')
   call begin
   do i=1,n
      a=flat(-12._kr,12._kr)
      b=mag(-20,3)
      call uw2(a,b,s,p)
      call put(s)
      call put(p)
   enddo
   call finish('purr.uw2')
   call begin
   do i=1,n
      l=pick(1,300)
      do j=1,l
         x(j)=mag(-3,3)
      enddo
      call fsort(x,l)
      call puts(x(1:l))
   enddo
   call finish('purr.fsort')
   call begin
   do i=1,n
      l=pick(2,300)
      x(1)=mag(-3,3)
      do j=2,l
         x(j)=x(j-1)+mag(-6,2)
      enddo
      a=flat(x(1),x(l))
      call fsrch(a,x,l,j,k)
      call put(real(j,kr))
      call put(real(k,kr))
   enddo
   call finish('purr.fsrch')
end subroutine purr_routines

subroutine leapr_routines
   use leapm
   real(kr)::a,b,c,z,bp(50),bm(50),sd(100)
   integer::i,j,k,l
   call begin
   do i=1,n
      call put(besk1(mag(-12,6)))
   enddo
   call finish('leapr.besk1')
   call begin
   do i=1,n
      a=mag(-12,5)
      b=mag(-6,2)
      c=mag(-4,3)
      call bfact(a,z,bp,bm,b,c)
      call put(z)
      call puts(bp)
      call puts(bm)
   enddo
   call finish('leapr.bfact')
   call begin
   do i=1,n
      l=pick(2,100)
      do j=1,l
         sd(j)=mag(-40,2)
      enddo
      a=mag(-8,-2)
      b=flat(0._kr,1.1_kr)*(a*l)
      call put(terps(sd,l,a,b))
   enddo
   call finish('leapr.terps')
   call begin
   do i=1,n
      j=pick(0,6)
      a=mag(-6,3)
      call bt(j,b,a)
      call put(b)
   enddo
   call finish('leapr.bt')
   call begin
   do i=1,n
      j=pick(0,6)
      k=pick(0,6)
      a=mag(-10,3)
      call put(sumh(j,k,a))
   enddo
   call finish('leapr.sumh')
   call begin
   do i=1,n
      j=pick(1,5)
      k=pick(0,9)
      l=pick(0,9)
      call put(formf(j,k,l,pick(0,20)))
   enddo
   call finish('leapr.formf')
end subroutine leapr_routines

subroutine groupr_routines
   use groupm
   integer,parameter::targets(4)=(/6012,26056,40090,92238/)
   integer,parameter::particles(4)=(/1,1001,2004,1002/)
   real(kr)::e,a,xs(10),sz(10)
   integer::i,j,k,l
   call begin
   do i=1,n
      j=particles(pick(1,4))
      k=particles(pick(1,4))
      l=targets(pick(1,4))
      e=mag(16,23)
      a=mag(12,22)
      call put(bach(j,k,l,e,a))
   enddo
   call finish('groupr.bach')
   call begin
   do i=1,n
      ! (never fewer than 2)
      l=pick(2,10)
      sz(1)=1.e10_kr
      do j=1,l
         if (j.gt.1) sz(j)=sz(j-1)/10
         xs(j)=mag(-3,8)
      enddo
      call terpu(a,mag(-1,36),xs,sz,l)
      call put(a)
   enddo
   call finish('groupr.terpu')
end subroutine groupr_routines

subroutine errorr_routines
   use errorm
   real(kr)::rho,rhoc,a,b,c,d,s(3),p,q
   integer::i,l,mu,nu,la
   call begin
   do i=1,n
      l=pick(0,4)
      rho=mag(-20,3)
      call efacphi(l,rho,p)
      call put(p)
   enddo
   call finish('errorr.efacphi')
   call begin
   do i=1,n
      l=pick(0,4)
      rho=mag(-20,3)
      q=0
      p=0
      call efacts(l,rho,q,p)
      call put(q)
      call put(p)
   enddo
   call finish('errorr.efacts')
   call begin
   do i=1,n
      l=pick(0,2)
      rho=mag(-12,3)
      rhoc=rho*flat(0.5_kr,2._kr)
      call eunfac(l,rho,rhoc,real(pick(1,2),kr),q,p)
      call put(q)
      call put(p)
   enddo
   call finish('errorr.eunfac')
end subroutine errorr_routines

subroutine acecm_routines
   use acecm
   integer,parameter::targets(4)=(/6012,26056,40090,92238/)
   integer,parameter::particles(4)=(/1,1001,2004,1002/)
   real(kr)::e,a,b,c,d
   integer::i,j,k,l
   call begin
   do i=1,n
      j=particles(pick(1,4))
      k=particles(pick(1,4))
      l=targets(pick(1,4))
      e=mag(16,23)
      a=mag(12,22)
      call put(bachaa(j,k,l,e,a))
   enddo
   call finish('acecm.bachaa')
   call begin
   do i=1,n
      a=mag(-12,3)
      b=mag(-3,3)
      c=mag(-3,3)
      d=flat(-1._kr,1._kr)
      e=1-2*pick(0,1)
      call put(eavl(a,1._kr,b,c,d,e))
   enddo
   call finish('acecm.eavl')
end subroutine acecm_routines

subroutine samm_routines
   use samm
   real(kr)::rho,p,dp,s2,s,q
   integer::i,l
   call begin
   do i=1,n
      l=pick(0,4)
      rho=mag(-12,4)
      call sinsix(rho,l,s2,s,dp,p,q)
      call put(s2)
      call put(s)
      call put(p)
      call put(q)
   enddo
   call finish('samm.sinsix')
   call begin
   do i=1,n
      ! (from l=5 on, the Fortran reads a value that it does not set)
      l=pick(0,4)
      rho=mag(-8,4)
      call put(pf(rho,l))
   enddo
   call finish('samm.pf')
end subroutine samm_routines

end program kernels
