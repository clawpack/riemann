! =====================================================
subroutine rpt2(ixy,imp,maxm,meqn,mwaves,maux,mbc,mx,ql,qr,aux1,aux2,aux3,asdq,bmasdq,bpasdq)
! =====================================================
    implicit none
    !Input
    integer, intent(in)  :: ixy,imp,maxm,meqn,mwaves,maux,mbc,mx
    double precision, dimension(meqn,1-mbc:maxm+mbc), intent(in) :: ql,qr
    double precision, dimension(maux,1-mbc:maxm+mbc), intent(in) :: aux1,aux2,aux3
    double precision, dimension(meqn,1-mbc:maxm+mbc), intent(in) :: asdq
    !Output
    double precision, dimension(meqn,1-mbc:maxm+mbc), intent(out) :: bmasdq,bpasdq
    
!     # Dummy transverse Riemann solver, for use in dimensionally-split algorithm.

    ! This solver has no transverse solver, so stop rather than return
    ! with bmasdq and bpasdq unset.
    write(*,*) 'Error: Dummy transverse Riemann solver called!'
    write(*,*) 'This Riemann solver has no transverse solver. Use dimensional'
    write(*,*) 'splitting, or set the number of transverse waves to 0.'
    stop 1
    end subroutine rpt2
