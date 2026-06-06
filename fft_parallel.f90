!================================================================
! fft.f90 - Enhanced FFT Module for Parallel Use
!================================================================
        module fft_mod
        use omp_lib
        implicit none
        private
        public fft, fft2, fft_parallel_1d, fft_setup, fft_cleanup

        ! Thread-local storage for FFT workspace
        complex*16, allocatable :: cstore(:)
        integer :: ntbl = 0
        !$OMP THREADPRIVATE(cstore, ntbl)

        contains

!---------------------------------------------------------
! Original FFT with thread safety improvements
!---------------------------------------------------------
        subroutine fft(x,n,isign)

        integer,    intent(in)    :: n,isign
        complex*16, intent(inout) :: x(n)
        complex*16                :: s,v,w
        integer                   :: j,jj,icnt,k,i,m
        real*8                    :: pi
        complex*16 :: dconjg

        ! Thread-safe workspace allocation
        if(.not. allocated(cstore) .or. n > ntbl) then
          if(allocated(cstore)) deallocate(cstore)
          allocate(cstore(3*n))
          ntbl = n
          
          ! Initialize roots of unity
          pi=4.d0*datan(1.0d0)
          j=1
          icnt=0
10        s=pi*(0.d0,1.d0)/dfloat(j)
          do 20 k=0,j-1
          icnt=icnt+1
20        cstore(icnt)=cdexp(s*dfloat(k))
          j=j+j
          if(j.lt.n)go to 10
        endif

        ! Bit reversal permutation
        j=1
        do 30 i=1,n
        if(i.le.j)then
        v=x(j)
        x(j)=x(i)
        x(i)=v
        end if
        m=n/2
25      continue
        if(j.gt.m)then
        j=j-m
        m=m/2
        if(m.ge.1)go to 25
        else
        j=j+m
        end if
30      continue

        ! FFT computation
        j=1
        icnt=0
40      jj=j+j
        do 50 k=1,j
        icnt=icnt+1
        w=cstore(icnt)
        if(isign.lt.0)w=dconjg(w)
        do 50 i=k,n,jj
        v=w*x(i+j)
        x(i+j)=x(i)-v
50      x(i)=x(i)+v
        j=jj
        if(j.lt.n) go to 40

        end subroutine fft

!---------------------------------------------------------
! Thread-safe version of fft2
!---------------------------------------------------------
        subroutine fft2(x,n,isign)

        integer,    intent(in)    :: n,isign
        complex*16, intent(inout) :: x(n)
        
        ! Simply call the main fft routine (now thread-safe)
        call fft(x, n, isign)
        
        end subroutine fft2

!---------------------------------------------------------
! Parallel 1D FFT for pencils
!---------------------------------------------------------
        subroutine fft_parallel_1d(data_3d, direction, axis)
        use omp_lib
        complex*16, intent(inout) :: data_3d(:,:,:)
        integer, intent(in) :: direction  ! 1 for forward, -1 for inverse  
        integer, intent(in) :: axis       ! 1=x, 2=y, 3=z
        
        integer :: i, j, k
        integer :: n1, n2, n3
        
        n1 = size(data_3d, 1)
        n2 = size(data_3d, 2) 
        n3 = size(data_3d, 3)
        
        select case(axis)
        case(1) ! FFT along first dimension
          !$OMP PARALLEL DO PRIVATE(j,k) SCHEDULE(STATIC)
          do k = 1, n3
            do j = 1, n2
              call fft(data_3d(:,j,k), n1, direction)
            enddo
          enddo
          !$OMP END PARALLEL DO
          
        case(2) ! FFT along second dimension  
          !$OMP PARALLEL DO PRIVATE(i,k) SCHEDULE(STATIC)
          do k = 1, n3
            do i = 1, n1
              call fft(data_3d(i,:,k), n2, direction)
            enddo
          enddo
          !$OMP END PARALLEL DO
          
        case(3) ! FFT along third dimension
          !$OMP PARALLEL DO PRIVATE(i,j) SCHEDULE(STATIC)  
          do j = 1, n2
            do i = 1, n1
              call fft(data_3d(i,j,:), n3, direction)
            enddo
          enddo
          !$OMP END PARALLEL DO
        end select
        
        end subroutine fft_parallel_1d

!---------------------------------------------------------
! Setup routine for FFT optimization
!---------------------------------------------------------
        subroutine fft_setup()
        ! Initialize any global FFT parameters if needed
        ! This could interface with FFTW if available
        end subroutine fft_setup

!---------------------------------------------------------
! Cleanup routine  
!---------------------------------------------------------
        subroutine fft_cleanup()
        !$OMP PARALLEL
        if(allocated(cstore)) deallocate(cstore)
        ntbl = 0
        !$OMP END PARALLEL
        end subroutine fft_cleanup

        end module fft_mod


!================================================================
! Additional Utility for Parallel FFT Communication
!================================================================

      module parallel_fft_utils
      use mpi
      implicit none
      private
      public :: redistribute_for_fft, redistribute_after_fft

      contains
      
      subroutine redistribute_for_fft(local_data, global_data, axis)
        ! Redistribute data to prepare for global FFT
        complex*16, intent(in) :: local_data(:,:,:)
        complex*16, intent(out) :: global_data(:,:,:)
        integer, intent(in) :: axis
        
        ! Implementation would depend on your specific decomposition
        ! This is a placeholder for the concept
        
      end subroutine redistribute_for_fft
      
      subroutine redistribute_after_fft(global_data, local_data, axis)
        ! Redistribute data back to local format after global FFT
        complex*16, intent(in) :: global_data(:,:,:)
        complex*16, intent(out) :: local_data(:,:,:)
        integer, intent(in) :: axis
        
        ! Implementation would depend on your specific decomposition
        
      end subroutine redistribute_after_fft
      
      end module parallel_fft_utils
