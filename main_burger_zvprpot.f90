PROGRAM YAV_SCHEME
IMPLICIT NONE

INTEGER NX, NT, I, J, M
REAL(8), ALLOCATABLE :: U(:), UN(:), X(:)
REAL(8) L, H, CFL, DT, TIME
REAL(8) C, C0, C1, PI, K

PI = 4.0 * ATAN(1.0)

OPEN(1,FILE='INPUT.TXT')
READ(1,*) L
READ(1,*) M
READ(1,*) C
READ(1,*) C0, C1
READ(1,*) NX
READ(1,*) NT
READ(1,*) CFL
CLOSE(1)

ALLOCATE(U(0:NX+1), UN(0:NX+1), X(0:NX+1))

K = M * PI / L ! M*PI/L
H = L / (NX-1)
DT = CFL * H / (C0+C1)
TIME = DT * NT


X(0) = -h
DO I = 1, NX+1
	X(I) = X(I - 1) + H
END DO

U(:) = 0.0
UN(:) = 0.0

CALL INITVALUE(X, U, NX, C0, C1, K)
CALL BOUNDVALUE(X, U, NX, C0, C1)

DO J = 1, NT
	DO I = 1, NX
		IF (U(I) >= 0.0) THEN
			UN(I) = U(I) - (DT / H) * (0.5 * U(I)**2 - 0.5 * U(I - 1)**2)
		ELSE
			UN(I) = U(I) - (DT / H) * (0.5 * U(I + 1)**2 - 0.5 * U(I)**2)
		END IF
	END DO
	CALL BOUNDVALUE(X, UN, NX, C0, C1)
	U = UN
END DO

OPEN(3,FILE='RES_YAV_UN.TXT')
DO I=1, NX
	WRITE(3,*) X(I),U(I)
END DO
CLOSE(3)

END PROGRAM

SUBROUTINE INITVALUE(X, U, N, C0, C1, K)
IMPLICIT NONE
INTEGER N, I
REAL(8) X(N), U(N), C0, C1, K

DO I = 1, N
	U(I) = C0 + C1 * SIN(K * X(I))
END DO

END SUBROUTINE

SUBROUTINE BOUNDVALUE(XC, UC, NC, CC0, CC1)
IMPLICIT NONE
INTEGER NC
REAL(8) XC(0:NC+1), UC(0:NC+1), CC0, CC1

UC(0) = UC(NC-1)
UC(NC+1) = UC(2)

END SUBROUTINE
