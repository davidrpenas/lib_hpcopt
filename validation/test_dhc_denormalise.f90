! validation/test_dhc_denormalise.f90 -- block 1na.
! dhc searches the unit box and maps a point back as xv*(XU-XL)+XL. At xv = 1
! that is (XU-XL)+XL, which is not XU in floating point: for 21 of the 143 pairs
! of bounds of PLANG 3.0.0 it is above XU (measured 2026-10-17; three of them
! below). The three pairs below are made up, of the same kind (ten decimals, a
! negative XL, a positive XU, (XU-XL)+XL above XU). dhc_denormalise, extracted
! VERBATIM from dhc.f90, must keep every mapped point in [XL, XU] and map the two
! corners to the bounds exactly.
PROGRAM test_dhc_denormalise
    USE scattersearchtypes
    IMPLICIT NONE
    INTEGER, PARAMETER :: DP = SELECTED_REAL_KIND(P=PRECISION_D, R=RANGE_D)
    REAL(KIND=DP), DIMENSION(3) :: XL = (/ -2.7046689407_DP, -1.4902671104_DP, -3.7615953201_DP /)
    REAL(KIND=DP), DIMENSION(3) :: XU = (/ 1.4525475218_DP, 3.8431268274_DP, 1.6178761385_DP /)
    REAL(KIND=DP), DIMENSION(3) :: xv, x
    INTEGER :: k, fails

    fails = 0
    xv = 1.0_DP
    IF (.NOT. ALL(xv * (XU - XL) + XL > XU)) THEN
        PRINT '(A)', 'FAIL: premise -- (XU-XL)+XL is not above XU for these bounds'
        fails = fails + 1
    END IF
    DO k = 0, 4
        SELECT CASE (k)
        CASE (0); xv = 0.0_DP
        CASE (1); xv = 1.0_DP
        CASE (2); xv = 0.5_DP
        CASE (3); xv = NEAREST(1.0_DP, -1.0_DP)
        CASE (4); xv = (/ 0.25_DP, 0.75_DP, 1.0_DP /)
        END SELECT
        CALL dhc_denormalise(xv, XL, XU, x)
        IF (ANY(x < XL) .OR. ANY(x > XU)) THEN
            PRINT '(A,I0)', 'FAIL: dhc_denormalise left [XL, XU] in case ', k
            fails = fails + 1
        END IF
    END DO
    xv = 0.0_DP
    CALL dhc_denormalise(xv, XL, XU, x)
    IF (ANY(x /= XL)) THEN
        PRINT '(A)', 'FAIL: xv = 0 does not map to XL exactly'
        fails = fails + 1
    END IF
    xv = 1.0_DP
    CALL dhc_denormalise(xv, XL, XU, x)
    IF (ANY(x /= XU)) THEN
        PRINT '(A)', 'FAIL: xv = 1 does not map to XU exactly'
        fails = fails + 1
    END IF
    IF (fails /= 0) CALL EXIT(1)
    PRINT '(A)', 'ok  : dhc_denormalise keeps the mapped point in [XL, XU], corners exact'
CONTAINS
#include "dhc_denormalise.inc"
END PROGRAM test_dhc_denormalise
