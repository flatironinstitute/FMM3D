      implicit real *8 (a-h,o-z)
      complex *16 z1,z2,zk,ima
      integer *8 i1,i2,i3,i4,i5,i6,i7
      data ima/(0.0d0,1.0d0)/

      done = 1
      pi = atan(done)*4

      ntest = 7

      z1 = 8 + ima*0.2d0

      rsc = 1.0d10
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i1)

      rsc = 1.0d-9
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i2)

      z1 = 5.0d0 + ima*5.0d0
      rsc = 1.0d10
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i3)

      rsc = 1.0d-9
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i4)

      z1 = 1.0d0 + ima*5.0d0
      rsc = 1.0d10
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i5)

      rsc = 1.0d-9
      zk = z1*2*pi/rsc
      call test_hfmm3d_scale(rsc,zk,i6)

      zk = 1.1d0
      call test_hfmm3d_near(zk,i7)
      
      nsuccess = i1+i2+i3+i4+i5+i6+i7
      open(unit=33,file='print_testres.txt',access='append')
      write(*,'(a,i2,a,i2,a)') 'Successfully completed ', nsuccess,
     1   ' out of ', ntest, ' in hfmm3d scale testing suite'
      write(33,'(a,i1,a,i1,a)') 'Successfully completed ', nsuccess,
     1   ' out of ', ntest, ' in hfmm3d scale testing suite'
      close(33)

      stop

      stop
      end


      subroutine test_hfmm3d_scale(rsc,zk,isuccess)
      
      implicit none
      integer *8 ns
      double precision, allocatable :: source(:,:)
      double complex, allocatable :: charge(:),dipvec(:,:)
      double complex, allocatable :: pot(:),potex(:)
      double complex, allocatable :: grad(:,:),gradex(:,:)

      double precision eps,rsc
      double complex eye,zk
      integer *8 i,j,k,ntest,ier,ione
      double precision hkrand,thresh,erra,ra
      integer *8 isuccess
      

      data eye/(0.0d0,1.0d0)/

c
cc      initialize printing routine
c
      call prini(6,13)
      write(*,*)
      write(*,*)
      write(*,*) "================================="
      write(*,*)
      write(*,*)


      ione = 1

      ns = 10000
      

      allocate(source(3,ns))
      allocate(charge(ns))
      allocate(dipvec(3,ns))
      allocate(pot(ns))
      allocate(grad(3,ns))


      eps = 0.51d-6


c
c   
c       example demonstrating use of 
c        source to source, charges, pot + gradient
c



c
cc      generate sources with distribution unif^2 
c
c
      do i=1,ns
        source(1,i) = hkrand(0)**2*rsc
        source(2,i) = hkrand(0)**2*rsc
        source(3,i) = hkrand(0)**2*rsc

        charge(i) = hkrand(0) + eye*hkrand(0)
        dipvec(1,i) = hkrand(0) + eye*hkrand(0)
        dipvec(2,i) = hkrand(0) + eye*hkrand(0)
        dipvec(3,i) = hkrand(0) + eye*hkrand(0)

        pot(i) = 0
        grad(1,i) = 0
        grad(2,i) = 0
        grad(3,i) = 0 
      enddo


      call hfmm3d_s_cd_g(eps,zk,ns,source,charge,dipvec,
     1      pot,grad,ier)
      ntest = 10
      allocate(potex(ntest),gradex(3,ntest))

      thresh = 2.0d0**(-51)*rsc

      do i=1,ntest
        potex(i) = 0
        gradex(1,i) = 0
        gradex(2,i) = 0
        gradex(3,i) = 0
      enddo

      call h3ddirectcdg(ione,zk,source,charge,dipvec,ns,source,
     1  ntest,potex,gradex,thresh)

      erra = 0
      ra = 0
      do i=1,ntest
        erra = erra + abs(potex(i)-pot(i))**2
        erra = erra + abs(gradex(1,i)-grad(1,i))**2
        erra = erra + abs(gradex(2,i)-grad(2,i))**2
        erra = erra + abs(gradex(3,i)-grad(3,i))**2

        ra = ra + abs(potex(i))**2
        ra = ra + abs(gradex(1,i))**2 + abs(gradex(2,i))**2 +
     1   abs(gradex(3,i))**2
      enddo

      call prin2('pot=*',pot,2*ntest)
      call prin2('potex=*',potex,2*ntest)

      erra = sqrt(erra/ra)

      call prin2('zk=*',zk,1)
      call prin2('rsc=*',rsc,1)
      call prin2('l2 rel err=*',erra,1)

      isuccess = 0

      if(erra.lt.5*eps) isuccess = 1
      

      return
      end
c----------------------------------------------------------
c


      subroutine test_hfmm3d_near(zk,isuccess)
c
c     Targets at distance 1e-10 from sources, in a root box whose
c     size is not a power of 2. Checks that rescaling the points to
c     the unit box does not perturb near interactions.
c
      implicit none
      integer *8 ns,i,j,ier,isuccess,ione
      double precision, allocatable :: source(:,:),targ(:,:)
      double precision, allocatable :: dnorm(:,:)
      complex *16, allocatable :: charge(:),dipvec(:,:)
      complex *16, allocatable :: pot(:),potex(:)
      complex *16, allocatable :: grad(:,:),gradex(:,:)
      complex *16 zk
      double precision eps,d,r,thresh,erra,ra,hkrand

      ns = 2000
      ione = 1
      allocate(source(3,ns),targ(3,ns),dnorm(3,ns))
      allocate(charge(ns),dipvec(3,ns))
      allocate(pot(ns),grad(3,ns),potex(ns),gradex(3,ns))

      eps = 0.51d-9
      d = 1.0d-10

      do i=1,ns
        do j=1,3
          dnorm(j,i) = 2*hkrand(0)-1
        enddo
        r = sqrt(dnorm(1,i)**2+dnorm(2,i)**2+dnorm(3,i)**2)
        do j=1,3
          dnorm(j,i) = dnorm(j,i)/r
          dipvec(j,i) = dnorm(j,i)
        enddo
        source(1,i) = 0.37d0 + 1.3d0*dnorm(1,i)
        source(2,i) = 0.21d0 + 1.3d0*dnorm(2,i)
        source(3,i) = -0.11d0 + 1.3d0*dnorm(3,i)
        do j=1,3
          targ(j,i) = source(j,i) + d*dnorm(j,i)
        enddo
        charge(i) = hkrand(0)-0.5d0
        potex(i) = 0
        do j=1,3
          gradex(j,i) = 0
        enddo
      enddo

      call hfmm3d_t_cd_g(eps,zk,ns,source,charge,dipvec,ns,targ,
     1      pot,grad,ier)

      thresh = 1.0d-300
      call h3ddirectcdg(ione,zk,source,charge,dipvec,ns,targ,ns,
     1      potex,gradex,thresh)

      erra = 0
      ra = 0
      do i=1,ns
        erra = erra + abs(potex(i)-pot(i))**2
        ra = ra + abs(potex(i))**2
        do j=1,3
          erra = erra + abs(gradex(j,i)-grad(j,i))**2
          ra = ra + abs(gradex(j,i))**2
        enddo
      enddo
      erra = sqrt(erra/ra)

      call prin2('near-field l2 rel err=*',erra,1)

      isuccess = 0
      if(erra.lt.5*eps) isuccess = 1

      return
      end
