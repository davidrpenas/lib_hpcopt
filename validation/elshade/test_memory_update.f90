! DETERMINISTIC TEST: update of the MF/MCR memories.
!
! Replicates LITERALLY the logic of uptade_adaptive_scheme
! (src/method_module_fortran/eSS/shade.f90, lines 626-684) over the same cases as
! test_memory_update.m, so it can be compared against the MATLAB reference number
! by number.
!
! Nothing is "fixed" here: the goal is to reproduce what the code does today, not
! what it ought to do.
!
!   gfortran -O0 -o test_memory_update test_memory_update.f90 && ./test_memory_update

program test_memory_update
    implicit none
    integer, parameter :: dp = kind(1.0d0)
    integer :: c
    real(dp) :: MF, MCR
    real(dp), allocatable :: SF(:), SCR(:), W(:)
    real(dp) :: MF_prev, MCR_prev
    character(len=28) :: case_name

    open(unit=10, file='fortran_out.txt', status='replace')
    write(10,'(A)') '# caso  MF  MCR  (lib_hpcopt, shade.f90 uptade_adaptive_scheme)'

    do c = 1, 6
        call make_case(c, case_name, SF, SCR, W, MF_prev, MCR_prev)
        call update_memories(SF, SCR, W, MF_prev, MCR_prev, MF, MCR)
        write(10,'(A28,1X,ES24.17,1X,ES24.17)') case_name, MF, MCR
        write(*,'(A28,A,ES24.17,A,ES24.17)') case_name, '  MF=', MF, '  MCR=', MCR
        deallocate(SF, SCR, W)
    end do

    close(10)
    write(*,'(A)') ''
    write(*,'(A)') 'Escrito fortran_out.txt'

contains

    ! LITERAL COPY of uptade_adaptive_scheme. The two lines that zero the
    ! accumulators are shade.f90:643-644, and they are kept because they are
    ! precisely what decides the outcome of case 4.
    subroutine update_memories(sf_in, scr_in, w_in, mf_prev_in, mcr_prev_in, mf_out, mcr_out)
        real(dp), intent(in)  :: sf_in(:), scr_in(:), w_in(:)
        real(dp), intent(in)  :: mf_prev_in, mcr_prev_in
        real(dp), intent(out) :: mf_out, mcr_out
        real(dp) :: temp_sum_sf, temp_sum_cr, sum1, weight, mcr_previo
        integer  :: i, n

        temp_sum_sf = 0d0
        temp_sum_cr = 0d0
        sum1 = 0d0

        ! shade.f90 (fixed): the previous value is SAVED before clearing the
        ! slot, because below it is reused as an accumulator.
        mcr_previo = mcr_prev_in
        mf_out  = 0d0
        mcr_out = 0d0

        n = size(w_in)
        do i = 1, n
            sum1 = sum1 + w_in(i)
        end do

        do i = 1, n
            weight = w_in(i) / sum1
            mf_out      = mf_out  + weight * sf_in(i)  * sf_in(i)
            temp_sum_sf = temp_sum_sf + weight * sf_in(i)
            mcr_out     = mcr_out + weight * scr_in(i) * scr_in(i)
            temp_sum_cr = temp_sum_cr + weight * scr_in(i)
        end do

        if (temp_sum_sf > 0d0) then
            mf_out = mf_out / temp_sum_sf
        else
            mf_out = 0.5d0
        end if

        ! The condition looks at the memory's PREVIOUS value, not at the
        ! accumulator: the terminal -1 is sticky.
        if ((temp_sum_cr .eq. 0d0) .or. (mcr_previo .le. -1d0)) then
            mcr_out = -1d0
        else
            mcr_out = mcr_out / temp_sum_cr
        end if

        if (.false.) print *, mf_prev_in
    end subroutine update_memories


    subroutine make_case(k, name, sf_o, scr_o, w_o, mfp, mcrp)
        integer, intent(in) :: k
        character(len=28), intent(out) :: name
        real(dp), allocatable, intent(out) :: sf_o(:), scr_o(:), w_o(:)
        real(dp), intent(out) :: mfp, mcrp

        mfp  = 0.5d0
        mcrp = 0.5d0

        select case (k)
        case (1)
            name = 'normal'
            allocate(sf_o(3), scr_o(3), w_o(3))
            sf_o  = [0.5d0, 0.8d0, 0.3d0]
            scr_o = [0.9d0, 0.4d0, 0.6d0]
            w_o   = [1.0d0, 2.0d0, 3.0d0]
        case (2)
            name = 'pesos_iguales'
            allocate(sf_o(4), scr_o(4), w_o(4))
            sf_o  = [0.2d0, 0.4d0, 0.6d0, 0.8d0]
            scr_o = [0.1d0, 0.3d0, 0.5d0, 0.7d0]
            w_o   = [1.0d0, 1.0d0, 1.0d0, 1.0d0]
        case (3)
            name = 'scr_todos_cero'
            allocate(sf_o(2), scr_o(2), w_o(2))
            sf_o  = [0.5d0, 0.7d0]
            scr_o = [0.0d0, 0.0d0]
            w_o   = [1.0d0, 1.0d0]
        case (4)
            name = 'terminal_persiste'
            allocate(sf_o(2), scr_o(2), w_o(2))
            sf_o  = [0.5d0, 0.7d0]
            scr_o = [0.8d0, 0.9d0]
            w_o   = [1.0d0, 1.0d0]
            mcrp  = -1d0            ! the memory was ALREADY terminal
        case (5)
            name = 'un_solo_exito'
            allocate(sf_o(1), scr_o(1), w_o(1))
            sf_o  = [0.37d0]
            scr_o = [0.62d0]
            w_o   = [1.0d0]
        case (6)
            name = 'pesos_desiguales'
            allocate(sf_o(2), scr_o(2), w_o(2))
            sf_o  = [0.9d0, 0.1d0]
            scr_o = [0.9d0, 0.1d0]
            w_o   = [1.0d-9, 1.0d0]
        end select
    end subroutine make_case

end program test_memory_update
