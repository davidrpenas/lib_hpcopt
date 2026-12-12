! S3: the adaptive local-solver roulette, the "+" of eLSHADE+. The Fortran
! roulette drew dhc / nl2sol / skip with w1 = w2 = 1/3 hard-coded and never
! touched them again, so the mechanism the "+" names -- spending the local
! budget on whichever solver is actually paying for it -- was absent: a solver
! that never improved fbest kept a third of the calls forever, and one that
! improved every time got no more.
!
! eLSHADEplus.m, for the arm that ran (:806-808 dhc, :817-819 fmincon):
!   improvement_rate = 1 - abs(fbest ./ max(eps, fbest_before))
!   w = min(improvement_rate, 0.9);  w = max(w, 0.1)
! and then, whichever arm ran (:828-832):
!   sw = w_dhc + w_fmincon;  if sw > 1, w_dhc = w_dhc/sw; w_fmincon = w_fmincon/sw; end
!
! The clip is what makes the rule usable: an arm that stops helping decays to
! 0.1 rather than to 0 (it keeps being sampled, so it can recover), and an arm
! that solves the problem outright is capped at 0.9 (the skip branch keeps a
! share, so the budget is never entirely local search).
!
! ONE DELIBERATE DIVERGENCE FROM MATLAB, NEGATIVE COSTS ONLY. MATLAB guards the
! denominator with max(eps, fbest_before) rather than max(eps, |fbest_before|),
! so on a negative cost -- a log-likelihood, a BBOB function with a negative
! optimum, which is what shade actually runs -- the denominator collapses to eps
! and every call scores the 0.1 floor however well it did (seen live on BBOB
! id 3: -320.886 -> -449.156 scored 0.1). The controller's fix (2026-09-12) is
! the plain relative decrease over the MAGNITUDE of the cost before the call,
! no shift, no dependence on where fbest_after lands:
!   (before - after) / max(eps, abs(before))
! clipped to [0,1] and then to [0.1,0.9]. For positive costs this is algebraically
! identical to MATLAB's 1 - abs(after/max(eps,before)) -- 1 - after/before =
! (before-after)/before -- so the rule is unchanged there: check_matlab_equivalence
! below proves it against the literal MATLAB expression over a sweep of positive
! pairs, and the negative cases are pinned so that a later change to either half
! stays visible. This replaces the calc_percentage-style shift the routine
! briefly carried (commit 9642412): that shift scaled the rate against the gap
! to the better cost, not against the incumbent's own magnitude, which is the
! controller's deliberate reason for reverting to abs(before) instead.
PROGRAM test_shade_roulette
  USE iso_c_binding
  USE common_functions, ONLY: shade_update_roulette_weight, shade_normalise_weights, &
                              SHADE_ROULETTE_W_MIN, SHADE_ROULETTE_W_MAX, SHADE_ROULETTE_W_INIT
  IMPLICIT NONE

  INTEGER :: fails = 0
  REAL(C_DOUBLE), PARAMETER :: TOL = 1.0d-12

  ! ------------------------------------------------------------ the clip rule
  ! Half the cost gone: (10-5)/10 = 0.5, inside [0.1, 0.9], kept as is.
  CALL check_w('improvement 50 per cent', 10.0d0, 5.0d0, 0.5d0)
  ! The local solver returned the incumbent. (10-10)/10 = 0, and the lower
  ! clip turns it into 0.1 -- not 0: the arm must stay reachable.
  CALL check_w('no improvement at all', 10.0d0, 10.0d0, 0.1d0)
  ! (100-1)/100 = 0.99, over the cap.
  CALL check_w('improvement 99 per cent clips at 0.9', 100.0d0, 1.0d0, 0.9d0)
  ! (10-0)/10 = 1, the extreme of the same cap.
  CALL check_w('cost driven to zero clips at 0.9', 10.0d0, 0.0d0, 0.9d0)
  ! 10 per cent: right at the lower clip, which must not move it.
  CALL check_w('improvement 10 per cent', 10.0d0, 9.0d0, 0.1d0)
  ! 20 per cent, clear of both clips.
  CALL check_w('improvement 20 per cent', 10.0d0, 8.0d0, 0.2d0)
  ! fbest cannot grow across a local search in shade (ssm_local_filters only
  ! writes fbest when the local solution is better), but the rule must still
  ! land inside the clip if it ever does: (10-20)/10 = -1, clipped to 0.
  CALL check_w('a worse cost clips at 0.1', 10.0d0, 20.0d0, 0.1d0)

  ! ------------------------------------------------------- the eps guard
  ! A zero reference: abs(before) = 0, so the denominator is max(eps, 0) = eps.
  ! The rate is hugely negative and the lower clip catches it. What matters is
  ! that it is finite, not a division by zero.
  CALL check_w('zero cost before the call does not divide by zero', 0.0d0, 1.0d0, 0.1d0)
  ! Both zero: (0-0)/eps = 0, no improvement, so the floor. Under the literal
  ! MATLAB expression this scored the 0.9 CAP -- 1 - |0/eps| = 1 -- which is the
  ! eps guard rewarding an arm that achieved nothing. Dividing by abs(before)
  ! states the improvement directly and is right here by construction.
  CALL check_w('zero before and after', 0.0d0, 0.0d0, 0.1d0)

  ! --------------------------------------- negative costs (the divergence)
  ! The reference is abs(before), not a shifted, always-positive value: the
  ! rate is the fraction of the incumbent's own magnitude that went away.
  ! -10 -> -20: (-10 - -20)/abs(-10) = 10/10 = 1, clipped to the cap. MATLAB
  ! scored this 0.1: max(eps,-10) is eps, the ratio is 9e16 and the floor
  ! caught a doubling of the objective.
  CALL check_w('negative costs, large improvement, clips at the cap', -10.0d0, -20.0d0, 0.9d0)
  ! -10 -> -11: (-10 - -11)/abs(-10) = 1/10 = 0.1, exactly the floor: a one-unit
  ! move on a magnitude-10 incumbent is a ten per cent improvement, which lands
  ! back on the floor by construction, not by the eps guard. MATLAB scored this
  ! 0.1 too, for the unrelated reason that its guard collapses on any negative
  ! before.
  CALL check_w('negative costs, small improvement, lands on the floor over abs(before)', &
               -10.0d0, -11.0d0, 0.1d0)
  ! A negative cost that got worse still scores no improvement:
  ! (-10 - -5)/abs(-10) = -5/10 = -0.5, clipped to 0, then the floor.
  CALL check_w('negative costs, a worse cost, clips at 0.1', -10.0d0, -5.0d0, 0.1d0)
  ! Crossing zero downwards: (10 - -5)/abs(10) = 15/10 = 1.5, clipped to 1 at
  ! the [0,1] stage, then the cap.
  CALL check_w('positive to negative crosses zero', 10.0d0, -5.0d0, 0.9d0)
  ! A positive cost that gets worse: (5-10)/abs(5) = -1, clipped to 0, floor.
  CALL check_w('a worsening positive cost clips at 0.1', 5.0d0, 10.0d0, 0.1d0)

  ! ---------------------------------------- equality with MATLAB, positive costs
  ! The divergence above is confined to negative costs. Wherever eLSHADE+'s own
  ! arithmetic is well defined -- a positive reference -- this must still be the
  ! literal MATLAB rule, so it is checked against the MATLAB expression itself
  ! rather than against hand-picked numbers.
  CALL check_matlab_equivalence()

  ! --------------------------------------------------------------- NaN guard
  ! A NaN rate must not propagate into a weight: it would make every roulette
  ! comparison false and silently disable the arm forever. This is a second,
  ! smaller divergence from MATLAB, where min(NaN,0.9) returns 0.9 and the arm
  ! would be promoted to the cap on a cost that is not a number; here it is
  ! demoted to the floor.
  CALL check_nan_guard()

  ! ------------------------------------------------------------ clip envelope
  CALL check_envelope()

  ! ------------------------------------------------------------ normalisation
  ! Both arms at the cap: 0.9 + 0.9 = 1.8 > 1, so both are divided by 1.8.
  CALL check_norm('both at the cap', 0.9d0, 0.9d0, 0.5d0, 0.5d0)
  ! Sum below 1: untouched, and the remainder is the skip probability.
  CALL check_norm('sum below one is untouched', 0.2d0, 0.3d0, 0.2d0, 0.3d0)
  ! Sum exactly 1: the MATLAB test is strictly greater, so nothing is divided.
  CALL check_norm('sum exactly one is untouched', 0.5d0, 0.5d0, 0.5d0, 0.5d0)
  ! The ratio between the arms survives the division: 0.9/0.3 = 3 before, and
  ! 0.75/0.25 = 3 after.
  CALL check_norm('the ratio between the arms survives', 0.9d0, 0.3d0, 0.75d0, 0.25d0)
  ! The floors: 0.1 + 0.1 = 0.2, well under 1.
  CALL check_norm('both at the floor', 0.1d0, 0.1d0, 0.1d0, 0.1d0)
  ! The division is the one place a clipped weight can leave [W_MIN, W_MAX], so
  ! the floor is reimposed after it. The extreme reachable state, 0.9/0.9, lands
  ! on 0.5/0.5 and stays well clear of the floor: for any pair the update routine
  ! can produce the reimposition is a no-op (if w2/sw < W_MIN then w1/sw > W_MAX,
  ! which needs w1 > W_MAX, and the update clips w1 at W_MAX). That proof needs
  ! the two clips to fit inside one draw, asserted next.
  CALL check_norm('a weight the cap allows never lands under the floor', &
                  0.9d0, 0.1d0, 0.9d0, 0.1d0)

  ! The two seeds shade starts from must already satisfy the invariant.
  IF (ABS(SHADE_ROULETTE_W_INIT - 1.0d0/3.0d0) .GT. TOL) THEN
     PRINT *, 'test_shade_roulette: SHADE_ROULETTE_W_INIT is', SHADE_ROULETTE_W_INIT, 'not 1/3'
     fails = fails + 1
  END IF
  IF (ABS(SHADE_ROULETTE_W_MIN - 0.1d0) .GT. TOL) THEN
     PRINT *, 'test_shade_roulette: SHADE_ROULETTE_W_MIN is', SHADE_ROULETTE_W_MIN, 'not 0.1'
     fails = fails + 1
  END IF
  IF (ABS(SHADE_ROULETTE_W_MAX - 0.9d0) .GT. TOL) THEN
     PRINT *, 'test_shade_roulette: SHADE_ROULETTE_W_MAX is', SHADE_ROULETTE_W_MAX, 'not 0.9'
     fails = fails + 1
  END IF
  ! The invariant the floor-after-division rests on: a floored weight and a
  ! capped weight must still fit inside a single uniform draw, or reimposing the
  ! floor could put the pair back over one and make the two arms overlap again.
  IF (SHADE_ROULETTE_W_MIN + SHADE_ROULETTE_W_MAX .GT. 1.0d0 + TOL) THEN
     PRINT *, 'test_shade_roulette: W_MIN + W_MAX is', &
              SHADE_ROULETTE_W_MIN + SHADE_ROULETTE_W_MAX, 'over one'
     fails = fails + 1
  END IF

  ! ------------------------------------------------------- the two combined
  ! The sequence shade runs: update the arm that ran, then renormalise. Two
  ! consecutive perfect dhc calls with nl2sol left at its seed must not push
  ! the pair over 1.
  CALL check_sequence()

  IF (fails .GT. 0) THEN
     PRINT *, 'test_shade_roulette: FAILED', fails
     STOP 1
  END IF
  PRINT *, 'test_shade_roulette: PASSED (0 failures)'

CONTAINS

  SUBROUTINE check_w(name, fbest_before, fbest_after, expected)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(C_DOUBLE), INTENT(IN) :: fbest_before, fbest_after, expected
    REAL(C_DOUBLE) :: w

    CALL shade_update_roulette_weight(w, fbest_before, fbest_after)
    IF (ABS(w - expected) .GT. TOL) THEN
       PRINT *, 'test_shade_roulette: ', name, ' gave', w, 'expected', expected
       fails = fails + 1
    END IF
  END SUBROUTINE check_w

  ! For a positive reference the sign-safe form must agree with eLSHADEplus.m
  ! :806-808 exactly -- the divergence is bought only where MATLAB's own guard
  ! breaks down. Compared against the MATLAB expression itself, so the claim
  ! cannot rot into a list of numbers that happen to match.
  SUBROUTINE check_matlab_equivalence()
    IMPLICIT NONE
    INTEGER :: i, j
    REAL(C_DOUBLE) :: w, matlab_w, before, after

    DO i = 1, 20
       before = REAL(i, C_DOUBLE) * 0.5d0
       DO j = 0, 20
          after = REAL(j, C_DOUBLE) * 0.5d0
          CALL shade_update_roulette_weight(w, before, after)
          matlab_w = 1.0d0 - ABS(after / MAX(EPSILON(1.0d0), before))
          matlab_w = MIN(matlab_w, 0.9d0)
          matlab_w = MAX(matlab_w, 0.1d0)
          IF (ABS(w - matlab_w) .GT. TOL) THEN
             PRINT *, 'test_shade_roulette: positive costs', before, after, 'gave', w, &
                      'but eLSHADE+ gives', matlab_w
             fails = fails + 1
          END IF
       END DO
    END DO
    ! The canonical case, spelled out: half the cost gone is 0.5 under both.
    CALL check_w('10 -> 5 is still 0.5, as in MATLAB', 10.0d0, 5.0d0, 0.5d0)
  END SUBROUTINE check_matlab_equivalence

  SUBROUTINE check_norm(name, w1_in, w2_in, e1, e2)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL(C_DOUBLE), INTENT(IN) :: w1_in, w2_in, e1, e2
    REAL(C_DOUBLE) :: w1, w2

    w1 = w1_in
    w2 = w2_in
    CALL shade_normalise_weights(w1, w2)
    IF ((ABS(w1 - e1) .GT. TOL) .OR. (ABS(w2 - e2) .GT. TOL)) THEN
       PRINT *, 'test_shade_roulette: ', name, ' gave', w1, w2, 'expected', e1, e2
       fails = fails + 1
    END IF
    ! The roulette reads w1 and 1-w2 as thresholds on a uniform draw: if they
    ! ever crossed, the dhc arm and the nl2sol arm would overlap and the draw
    ! would take whichever the IF tested first.
    IF (w1 + w2 .GT. 1.0d0 + TOL) THEN
       PRINT *, 'test_shade_roulette: ', name, ' left a sum over one:', w1 + w2
       fails = fails + 1
    END IF
    ! And neither arm may be left under the floor, or it decays towards never
    ! being drawn at all.
    IF ((w1 .LT. SHADE_ROULETTE_W_MIN - TOL) .OR. (w2 .LT. SHADE_ROULETTE_W_MIN - TOL)) THEN
       PRINT *, 'test_shade_roulette: ', name, ' left a weight under the floor:', w1, w2
       fails = fails + 1
    END IF
  END SUBROUTINE check_norm

  ! A NaN cost -- which this library does produce, and guards against in the
  ! Lehmer weights for the same reason -- must not become a NaN weight.
  SUBROUTINE check_nan_guard()
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_value, ieee_quiet_nan
    IMPLICIT NONE
    REAL(C_DOUBLE) :: w, nan_value

    nan_value = ieee_value(1.0d0, ieee_quiet_nan)
    CALL shade_update_roulette_weight(w, 10.0d0, nan_value)
    IF (w .NE. w) THEN
       PRINT *, 'test_shade_roulette: a NaN cost produced a NaN weight'
       fails = fails + 1
    ELSE IF ((w .LT. SHADE_ROULETTE_W_MIN - TOL) .OR. (w .GT. SHADE_ROULETTE_W_MAX + TOL)) THEN
       PRINT *, 'test_shade_roulette: a NaN cost produced', w, 'outside the clip'
       fails = fails + 1
    END IF
    ! The divergence stated: MATLAB's min(NaN, 0.9) returns 0.9 and would promote
    ! the arm; here it is demoted to the floor.
    IF (ABS(w - SHADE_ROULETTE_W_MIN) .GT. TOL) THEN
       PRINT *, 'test_shade_roulette: a NaN cost gave', w, 'not the floor'
       fails = fails + 1
    END IF
    CALL shade_update_roulette_weight(w, nan_value, 1.0d0)
    IF (w .NE. w) THEN
       PRINT *, 'test_shade_roulette: a NaN cost before produced a NaN weight'
       fails = fails + 1
    END IF
  END SUBROUTINE check_nan_guard

  ! Whatever the pair of costs, the weight is a probability inside the clip.
  SUBROUTINE check_envelope()
    IMPLICIT NONE
    INTEGER :: i
    REAL(C_DOUBLE) :: w, before, after

    DO i = -50, 50
       before = REAL(i, C_DOUBLE)
       after = REAL(50 - i, C_DOUBLE) * 0.37d0
       CALL shade_update_roulette_weight(w, before, after)
       IF ((w .LT. SHADE_ROULETTE_W_MIN - TOL) .OR. (w .GT. SHADE_ROULETTE_W_MAX + TOL)) THEN
          PRINT *, 'test_shade_roulette: costs', before, after, 'gave', w, 'outside the clip'
          fails = fails + 1
       END IF
    END DO
  END SUBROUTINE check_envelope

  SUBROUTINE check_sequence()
    IMPLICIT NONE
    REAL(C_DOUBLE) :: w1, w2

    w1 = SHADE_ROULETTE_W_INIT
    w2 = SHADE_ROULETTE_W_INIT

    ! dhc halves the cost.
    CALL shade_update_roulette_weight(w1, 10.0d0, 5.0d0)
    CALL shade_normalise_weights(w1, w2)
    IF (ABS(w1 - 0.5d0) .GT. TOL) THEN
       PRINT *, 'test_shade_roulette: sequence step 1 gave w1 =', w1, 'expected 0.5'
       fails = fails + 1
    END IF

    ! nl2sol returns the incumbent: it decays to the floor.
    CALL shade_update_roulette_weight(w2, 5.0d0, 5.0d0)
    CALL shade_normalise_weights(w1, w2)
    IF ((ABS(w1 - 0.5d0) .GT. TOL) .OR. (ABS(w2 - 0.1d0) .GT. TOL)) THEN
       PRINT *, 'test_shade_roulette: sequence step 2 gave', w1, w2, 'expected 0.5 0.1'
       fails = fails + 1
    END IF

    ! dhc solves it outright: 0.9 + 0.1 = 1.0, which is not over 1, so nothing
    ! is renormalised and the skip branch keeps probability 0.
    CALL shade_update_roulette_weight(w1, 5.0d0, 0.0d0)
    CALL shade_normalise_weights(w1, w2)
    IF ((ABS(w1 - 0.9d0) .GT. TOL) .OR. (ABS(w2 - 0.1d0) .GT. TOL)) THEN
       PRINT *, 'test_shade_roulette: sequence step 3 gave', w1, w2, 'expected 0.9 0.1'
       fails = fails + 1
    END IF

    ! Both arms at the cap is the case that needs the renormalisation: without
    ! it the nl2sol threshold 1-w2 = 0.1 would sit below the dhc threshold
    ! w1 = 0.9 and the two arms would overlap over 80 per cent of the draw.
    CALL shade_update_roulette_weight(w2, 5.0d0, 0.0d0)
    CALL shade_normalise_weights(w1, w2)
    IF ((ABS(w1 - 0.5d0) .GT. TOL) .OR. (ABS(w2 - 0.5d0) .GT. TOL)) THEN
       PRINT *, 'test_shade_roulette: sequence step 4 gave', w1, w2, 'expected 0.5 0.5'
       fails = fails + 1
    END IF

    ! And the divergence in the sequence: a negative cost that improves must now
    ! move the weight up, which is the whole reason for the change. -320.886 ->
    ! -449.156 is the pair measured live on BBOB id 3, where the literal MATLAB
    ! guard scored it 0.1. Over abs(before) the rate is
    ! 128.2694733937 / 320.8860689397 = 0.3997352512607956..., well inside the
    ! clip, so it is checked with a looser 1e-6 tolerance rather than TOL's
    ! 1e-12: the expected literal is written to 10 significant figures, not
    ! bit-for-bit against the routine's own arithmetic.
    CALL shade_update_roulette_weight(w1, -320.8860689397d0, -449.1555423334d0)
    IF (ABS(w1 - 0.3997352513d0) .GT. 1.0d-6) THEN
       PRINT *, 'test_shade_roulette: the BBOB id 3 pair gave', w1, 'expected 0.3997352513'
       fails = fails + 1
    END IF
  END SUBROUTINE check_sequence

END PROGRAM test_shade_roulette
