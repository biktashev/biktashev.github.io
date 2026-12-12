      SUBROUTINE WEIGHTS1 (Z, X, N, M, C)
      IMPLICIT REAL*8 (A-H, O-Z)
      DIMENSION X(0:N), C(0:N, 0:M)

      C1 = 1.0D0
      C4 = X(0)-Z

      DO 10 K=0,M
         DO 10 J=0,N
 10          C(J,K) = 0.0D0

      C(0,0) = 1.0D0

      DO 50 I=1,N
         MN = MIN(I,M)
         C2 = 1.0D0
         C5 = C4
         C4 = X(I)-Z

         DO 40 J=0,I-1
            C3 = X(I)-X(J)
            C2 = C2*C3
            IF (J.EQ.I-1) THEN
               DO 20 K=MN,1,-1
 20               C(I,K) = C1*(K*C(I-1,K-1)-C5*C(I-1,K))/C2
               C(I,0) = -C1*C5*C(I-1,0)/C2
            ENDIF
            DO 30 K=MN,1,-1
 30            C(J,K)= (C4*C(J,K)-K*C(J,K-1))/C3

 40         C(J,0) = C4*C(J,0)/C3
 50      C1 = C2


      RETURN
      END
