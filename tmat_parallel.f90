!================================================================
! tmat.f90 - Transformation Matrix Module (Thread-Safe Version)
!================================================================
      module t_matrx
      use omp_lib
      implicit none
      private
      public tmatrx, alegen, gauleg

      contains   

!------------------------------------------------------!
!     tmat subroutine calculates unitary transformation 
!     matrix for DVR-FBR transformation.
!     Thread-safe version for parallel execution
!-------------------------------------------------------!              

      subroutine tmatrx(n,m,x,w,tmat) 
      implicit none
      
      integer,    intent(in)  :: n, m
      real*8,     intent(in)  :: x(n),w(n)
      real*8,     intent(out) :: tmat(m:n-1,n)
      integer            :: il,ig
      real*8             :: pmjx(m:n),pmj(m:n,n)
      real*8             :: xx
      integer :: ig1,ig2 
      real*8  :: temp    
 
       ! To get normalised Associated Legendre polynomials pmj
       ! Parallelized with OpenMP
       !$OMP PARALLEL DO PRIVATE(ig,xx,pmjx) SCHEDULE(STATIC)
       do ig=1,n
       xx=x(ig)
       call alegen(m,xx,n,pmjx)
       pmj(m:n,ig)=pmjx(m:n)*dsqrt(w(ig))
       enddo
       !$OMP END PARALLEL DO

       ! To get Transformation matrix tmat
       !$OMP PARALLEL DO PRIVATE(il) SCHEDULE(STATIC)
       do il=m,n-1
       tmat(il,1:n)=pmj(il,1:n)
       enddo  
       !$OMP END PARALLEL DO
       
       ! Unitarity check (optional, can be disabled for production)
       if (.false.) then  ! Set to .true. for debugging
         do ig1=1,n
         do ig2=1,n
            temp=0.d0
            do il=m,n-1
            temp = temp + tmat(il,ig1)*tmat(il,ig2)
            enddo
            if(ig1 == ig2)then
            write(10,*)temp
            else
            write(20,*)temp 
            endif
         enddo
         enddo   
       endif

      end subroutine tmatrx       
    
!-----------------------------------------------------!
!    Alegen subroutine - unchanged, thread-safe
!------------------------------------------------------!          

      subroutine alegen(m,x,nj,pmjx)
       
      integer, intent(in)   :: m,nj
      real*8,  intent(in)   :: x
      real*8,  intent(out)  :: pmjx(m:nj)
      integer               :: i,jj
      real*8                :: pjmm,somx2,fact,pjm,pj,di1,di2,dnorm

      ! To find P_m^m (x) 
      pjmm=1.d0            !if m=0
      if( m > 0)then
      somx2=dsqrt((1.d0-x)*(1.d0+x))
      fact=1.d0
        do i=1,m
        pjmm=pjmm*fact*somx2
        fact=fact+2.d0
        enddo
      endif
      pmjx(m)=pjmm
    
      ! To find P_m+1^m(x)
      pjm=pjmm*x*dfloat(2*m+1)
      pmjx(m+1)=pjm

      ! To find P_m+2^m(x) to P_nj^m(x)
      do jj=m+2,nj
      pj=((dfloat(2*jj-1)*x*pjm)-(dfloat(jj+m-1)*pjmm))/(dfloat(jj-m))
      pmjx(jj)=pj
      pjmm=pjm
      pjm=pj
      enddo
     
      ! Normalisation 
      do jj=m,nj
         di1=1.d0                           
         di2=jj+m
         do i=1,2*m
         di1=di1*di2
         di2=di2-1.d0
         enddo 
         dnorm=dsqrt(dfloat(2*jj+1)/(2.d0*di1))
         pmjx(jj)=dnorm*pmjx(jj)
      enddo 
       
      end subroutine alegen

!-----------------------------------------------------!
!    Gauleg subroutine - unchanged, called once                                               
!-----------------------------------------------------!

      subroutine  gauleg (x,w,g,n)

      integer, intent(in)  :: n
      real*8,  intent(out) :: x(n),w(n),g(n)
     
      real*8,  parameter   :: eps = 3.d-14 
      real*8               :: x1,x2,xm,z,z1,p1,p2,p3,pp
      integer              :: m,i,j

      x1= 1.d0
      x2=-1.d0
      m=(n+1)/2
      xm=0.5d0*(x2+x1)
      x1=0.5d0*(x1-x2)
      do 12 i=1,m
      z=cos(3.141592654d0*(i-0.25d0)/(n+0.5d0))
1     continue
      p1=1.d0
      p2=0.d0
      do 11 j=1,n
              p3=p2
              p2=p1
              p1=((2.d0*j-1.d0)*z*p2-(j-1.d0)*p3)/j
11    continue
      pp=n*(z*p1-p2)/(z*z-1.d0)
      z1=z
      z=z1-p1/pp
      if(abs(z-z1).gt.eps)goto 1
      x(i)=xm+x1*z
      g(i)=acos(x(i))
      x(n+1-i)=xm-x1*z
      g(n+1-i)=acos(x(n+1-i))
      w(i)=2.d0*x1/((1.d0-z*z)*pp*pp)
      w(n+1-i)=w(i)
12    continue

      end subroutine gauleg

      end module t_matrx
