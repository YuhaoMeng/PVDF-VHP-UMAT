C  UMAT_PVDF_VHVP: visco-hyperelastic-plastic model for PVDF
C  (Abaqus/Standard). PROPS and STATEV are listed in README.md.
      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
      INCLUDE 'ABA_PARAM.INC'
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
      PARAMETER (MXPR=40, MXSV=21+6*MXPR)
      DIMENSION SV0(MXSV),SV1(MXSV),SVP(MXSV),SIG(6),SIGP(6),
     1 FP(3,3),DF(3,3),EKL(3,3),A(3,3),B(3,3),IK(6),IL(6),ICMP(6)
      DATA IK /1,2,3,1,1,2/
      DATA IL /1,2,3,2,3,3/
      IF (NDI.NE.3) THEN
        WRITE(7,*) '*** UMAT_PVDF: plane stress (NDI<3) not supported'
        CALL XIT
      END IF
      NT  = NINT(PROPS(9))
      NPR = NINT(PROPS(10))
      NREQ = 21 + 6*NPR
      IF (NPR.LT.1 .OR. NPR.GT.MXPR .OR. NT.LT.1 .OR. NT.GT.10) THEN
        WRITE(7,*) '*** UMAT_PVDF: NPR must be 1..40, NT 1..10'
        CALL XIT
      END IF
      IF (NPROPS.LT.12+7*NT+2*NPR) THEN
        WRITE(7,*) '*** UMAT_PVDF: NPROPS too small, need ',
     1             12+7*NT+2*NPR
        CALL XIT
      END IF
      IF (NSTATV.LT.NREQ) THEN
        WRITE(7,*) '*** UMAT_PVDF: NSTATV too small, need ', NREQ
        CALL XIT
      END IF
      IF (NTENS.EQ.6) THEN
        DO I = 1, 6
          ICMP(I) = I
        END DO
      ELSE
        DO I = 1, 4
          ICMP(I) = I
        END DO
      END IF
      DO I = 1, NREQ
        SV0(I) = STATEV(I)
      END DO
      IF (SV0(6).LT.0.5D0) THEN
        DO I = 1, NREQ
          SV0(I) = 0.D0
        END DO
        SV0(7)  = 1.D0
        SV0(11) = 1.D0
        SV0(15) = 1.D0
        SV0(6)  = 1.D0
      END IF
      CALL PV_ROT6(SV0(16), DROT)
      DO IP = 1, NPR
        CALL PV_ROT6(SV0(22+6*(IP-1)), DROT)
      END DO
      TMID = TEMP + 0.5D0*DTEMP
      TEND = TEMP + DTEMP
      CALL PV_UPD(DFGRD1, PROPS, NPROPS, SV0, SV1, NREQ, DTIME,
     1            TMID, TEND, SIG, IERR)
      IF (IERR.NE.0) THEN
        PNEWDT = 0.25D0
        RETURN
      END IF
      DO I = 1, NTENS
        STRESS(I) = SIG(ICMP(I))
      END DO
      DO I = 1, NREQ
        STATEV(I) = SV1(I)
      END DO
      CALL PV_DET3(DFGRD1, DJ)
      EPS = PROPS(12)
      IF (EPS.LE.0.D0) EPS = 1.0D-7
      DO M = 1, NTENS
        KK = IK(ICMP(M))
        LL = IL(ICMP(M))
        DO I = 1, 3
          DO J = 1, 3
            EKL(I,J) = 0.D0
          END DO
        END DO
        EKL(KK,LL) = EKL(KK,LL) + 0.5D0*EPS
        EKL(LL,KK) = EKL(LL,KK) + 0.5D0*EPS
        CALL PV_MM(EKL, DFGRD1, DF)
        DO I = 1, 3
          DO J = 1, 3
            FP(I,J) = DFGRD1(I,J) + DF(I,J)
          END DO
        END DO
        CALL PV_UPD(FP, PROPS, NPROPS, SV0, SVP, NREQ, DTIME,
     1              TMID, TEND, SIGP, IERR)
        CALL PV_DET3(FP, DJP)
        DO I = 1, NTENS
          DDSDDE(I,M) = (DJP*SIGP(ICMP(I)) - DJ*SIG(ICMP(I)))
     1                  /(DJ*EPS)
        END DO
      END DO
      SSE = 0.D0
      SPD = 0.D0
      SCD = 0.D0
      RETURN
      END
      SUBROUTINE PV_UPD(F, PROPS, NPROPS, SVIN, SVOUT, NREQ, DT,
     1                  TMID, TEND, SIG, IERR)
      IMPLICIT NONE
      INTEGER NPROPS, NREQ, IERR
      DOUBLE PRECISION F(3,3), PROPS(NPROPS), SVIN(NREQ), SVOUT(NREQ)
      DOUBLE PRECISION DT, TMID, TEND, SIG(6)
      INTEGER MXPR
      PARAMETER (MXPR=40)
      INTEGER NT, NPR, KFLOW, I, J, IP, IB, IOFF
      DOUBLE PRECISION BK, T0, D1, D2, PV, QV, SIGY, G0
      DOUBLE PRECISION C1, C2, C3, ETA, GAM, EY, DEN, ALOGAT, DXI
      DOUBLE PRECISION DJ, BB(3,3), EV(3), VV(3,3), EL(3), ELM, EEQ
      DOUBLE PRECISION FVP(3,3), FVPI(3,3), FVE(3,3), FVET(3,3)
      DOUBLE PRECISION TDT(3,3), TD(3,3), TDN(3,3), TTR(3,3)
      DOUBLE PRECISION HI(3,3), EX(MXPR), FC(MXPR), GI, TAUI, X
      DOUBLE PRECISION TEQ, SEQ, EMXO, EPSO, EMXN, DG, ANRM(3,3)
      DOUBLE PRECISION EXPN(3,3), FVEI(3,3), TDEV(3,3), PK, TRS
      DOUBLE PRECISION DV(6), HV(6), SV(6)
      IERR = 0
      BK   = PROPS(1)
      T0   = PROPS(2)
      D1   = PROPS(3)
      D2   = PROPS(4)
      PV   = PROPS(5)
      QV   = PROPS(6)
      SIGY = PROPS(7)
      KFLOW= NINT(PROPS(8))
      NT   = NINT(PROPS(9))
      NPR  = NINT(PROPS(10))
      G0   = PROPS(11)
      IOFF = 12 + 7*NT
      CALL PV_TINT(PROPS(13), NT, TEND, C1, C2, C3, ETA, GAM, EY)
      DEN = D2 + TMID - T0
      IF (DEN.LT.1.D-6) DEN = 1.D-6
      ALOGAT = -D1*(TMID - T0)/DEN
      IF (ALOGAT.GT. 40.D0) ALOGAT =  40.D0
      IF (ALOGAT.LT.-40.D0) ALOGAT = -40.D0
      DXI = DT/(10.D0**ALOGAT)
      DO IP = 1, NPR
        TAUI = PROPS(IOFF + 2*IP)
        X = DXI/TAUI
        IF (X.GT.700.D0) THEN
          EX(IP) = 0.D0
          FC(IP) = 1.D0/X
        ELSE IF (X.GT.1.D-8) THEN
          EX(IP) = EXP(-X)
          FC(IP) = (1.D0 - EX(IP))/X
        ELSE
          EX(IP) = 1.D0 - X
          FC(IP) = 1.D0 - 0.5D0*X
        END IF
      END DO
      CALL PV_DET3(F, DJ)
      IF (DJ.LE.1.D-8) THEN
        IERR = 1
        RETURN
      END IF
      CALL PV_MMT(F, F, BB)
      CALL PV_JACOBI(BB, EV, VV)
      DO I = 1, 3
        IF (EV(I).LE.0.D0) THEN
          IERR = 1
          RETURN
        END IF
        EL(I) = 0.5D0*LOG(EV(I))
      END DO
      ELM = (EL(1)+EL(2)+EL(3))/3.D0
      EEQ = SQRT(2.D0/3.D0*((EL(1)-ELM)**2+(EL(2)-ELM)**2
     1                     +(EL(3)-ELM)**2))
      DO I = 1, 3
        DO J = 1, 3
          FVP(I,J) = SVIN(7 + 3*(I-1) + (J-1))
        END DO
      END DO
      CALL PV_INV3(FVP, FVPI, IERR)
      IF (IERR.NE.0) RETURN
      CALL PV_MM(F, FVPI, FVET)
      CALL PV_HYP(FVET, C1, C2, C3, ETA, GAM, TDT)
      CALL PV_V2M(SVIN(16), TDN)
      DO I = 1, 3
        DO J = 1, 3
          TTR(I,J) = G0*TDT(I,J)
        END DO
      END DO
      DO IP = 1, NPR
        GI = PROPS(IOFF + 2*IP - 1)
        CALL PV_V2M(SVIN(22+6*(IP-1)), HI)
        DO I = 1, 3
          DO J = 1, 3
            TTR(I,J) = TTR(I,J) + EX(IP)*HI(I,J)
     1               + GI*FC(IP)*(TDT(I,J) - TDN(I,J))
          END DO
        END DO
      END DO
      TRS = 0.D0
      DO I = 1, 3
        DO J = 1, 3
          TRS = TRS + TTR(I,J)**2
        END DO
      END DO
      TEQ = SQRT(1.5D0*TRS)
      SEQ = TEQ/DJ
      EMXO = SVIN(3)
      EPSO = SVIN(2)
      EMXN = MAX(EMXO, EEQ)
      DG = 0.D0
      IF (KFLOW.EQ.2) THEN
        DG = PV*(MAX(EEQ-EY,0.D0)**QV - MAX(EPSO-EY,0.D0)**QV)
      ELSE
        DG = PV*(MAX(EMXN-EY,0.D0)**QV - MAX(EMXO-EY,0.D0)**QV)
      END IF
      IF (DG.LT.0.D0) DG = 0.D0
      IF (SIGY.GT.0.D0 .AND. SEQ.LE.SIGY) DG = 0.D0
      IF (TEQ.LT.1.D-12) DG = 0.D0
      IF (DG.GT.0.D0) THEN
        DO I = 1, 3
          DO J = 1, 3
            ANRM(I,J) = -DG*1.5D0*TTR(I,J)/TEQ
          END DO
        END DO
        CALL PV_EXPM(ANRM, EXPN)
        CALL PV_MM(EXPN, FVET, FVE)
        CALL PV_INV3(FVE, FVEI, IERR)
        IF (IERR.NE.0) RETURN
        CALL PV_MM(FVEI, F, FVP)
        CALL PV_HYP(FVE, C1, C2, C3, ETA, GAM, TD)
      ELSE
        DO I = 1, 3
          DO J = 1, 3
            TD(I,J) = TDT(I,J)
          END DO
        END DO
      END IF
      DO I = 1, 3
        DO J = 1, 3
          TDEV(I,J) = G0*TD(I,J)
        END DO
      END DO
      DO IP = 1, NPR
        GI = PROPS(IOFF + 2*IP - 1)
        IB = 22 + 6*(IP-1)
        CALL PV_V2M(SVIN(IB), HI)
        DO I = 1, 3
          DO J = 1, 3
            HI(I,J) = EX(IP)*HI(I,J) + GI*FC(IP)*(TD(I,J)-TDN(I,J))
            TDEV(I,J) = TDEV(I,J) + HI(I,J)
          END DO
        END DO
        CALL PV_M2V(HI, HV)
        DO I = 1, 6
          SVOUT(IB + I - 1) = HV(I)
        END DO
      END DO
      PK = BK*LOG(DJ)
      CALL PV_M2V(TDEV, DV)
      DO I = 1, 3
        SIG(I) = (DV(I) + PK)/DJ
      END DO
      DO I = 4, 6
        SIG(I) = DV(I)/DJ
      END DO
      SVOUT(1) = SVIN(1) + DG
      SVOUT(2) = EEQ
      SVOUT(3) = EMXN
      SVOUT(4) = ALOGAT
      SV(1) = SIG(1)-SIG(2)
      SV(2) = SIG(2)-SIG(3)
      SV(3) = SIG(3)-SIG(1)
      SVOUT(5) = SQRT(0.5D0*(SV(1)**2+SV(2)**2+SV(3)**2)
     1          + 3.D0*(SIG(4)**2+SIG(5)**2+SIG(6)**2))
      SVOUT(6) = 1.D0
      DO I = 1, 3
        DO J = 1, 3
          SVOUT(7 + 3*(I-1) + (J-1)) = FVP(I,J)
        END DO
      END DO
      CALL PV_M2V(TD, DV)
      DO I = 1, 6
        SVOUT(15 + I) = DV(I)
      END DO
      RETURN
      END
      SUBROUTINE PV_HYP(FE, C1, C2, C3, ETA, GAM, TD)
      IMPLICIT NONE
      DOUBLE PRECISION FE(3,3), C1, C2, C3, ETA, GAM, TD(3,3)
      DOUBLE PRECISION DJ, BB(3,3), B2(3,3), SC, AI1, AI2, TR2
      DOUBLE PRECISION W1, W2, ARG, DNM, A(3,3), TRA
      INTEGER I, J
      CALL PV_DET3(FE, DJ)
      CALL PV_MMT(FE, FE, BB)
      SC = DJ**(-2.D0/3.D0)
      DO I = 1, 3
        DO J = 1, 3
          BB(I,J) = SC*BB(I,J)
        END DO
      END DO
      CALL PV_MM(BB, BB, B2)
      AI1 = BB(1,1) + BB(2,2) + BB(3,3)
      TR2 = B2(1,1) + B2(2,2) + B2(3,3)
      AI2 = 0.5D0*(AI1*AI1 - TR2)
      ARG = ETA*(AI1 - 3.D0)**2
      IF (ARG.GT.300.D0) ARG = 300.D0
      W1 = C1*EXP(ARG)
      DNM = AI2 - 3.D0 + GAM
      IF (DNM.LT.1.D-12) DNM = 1.D-12
      W2 = C2/DNM + C3
      DO I = 1, 3
        DO J = 1, 3
          A(I,J) = 2.D0*((W1 + AI1*W2)*BB(I,J) - W2*B2(I,J))
        END DO
      END DO
      TRA = (A(1,1) + A(2,2) + A(3,3))/3.D0
      DO I = 1, 3
        DO J = 1, 3
          TD(I,J) = A(I,J)
        END DO
        TD(I,I) = TD(I,I) - TRA
      END DO
      RETURN
      END
      SUBROUTINE PV_TINT(TAB, NT, T, C1, C2, C3, ETA, GAM, EY)
      IMPLICIT NONE
      INTEGER NT, K, I
      DOUBLE PRECISION TAB(7,NT), T, C1, C2, C3, ETA, GAM, EY
      DOUBLE PRECISION R(6), W
      IF (NT.EQ.1 .OR. T.LE.TAB(1,1)) THEN
        DO I = 1, 6
          R(I) = TAB(I+1,1)
        END DO
      ELSE IF (T.GE.TAB(1,NT)) THEN
        DO I = 1, 6
          R(I) = TAB(I+1,NT)
        END DO
      ELSE
        K = 1
        DO I = 1, NT-1
          IF (T.GE.TAB(1,I) .AND. T.LE.TAB(1,I+1)) K = I
        END DO
        W = (T - TAB(1,K))/(TAB(1,K+1) - TAB(1,K))
        DO I = 1, 6
          R(I) = (1.D0-W)*TAB(I+1,K) + W*TAB(I+1,K+1)
        END DO
      END IF
      C1 = R(1)
      C2 = R(2)
      C3 = R(3)
      ETA= R(4)
      GAM= R(5)
      EY = R(6)
      RETURN
      END
      SUBROUTINE PV_MM(A, B, C)
      IMPLICIT NONE
      DOUBLE PRECISION A(3,3), B(3,3), C(3,3)
      INTEGER I, J, K
      DO I = 1, 3
        DO J = 1, 3
          C(I,J) = 0.D0
          DO K = 1, 3
            C(I,J) = C(I,J) + A(I,K)*B(K,J)
          END DO
        END DO
      END DO
      RETURN
      END
      SUBROUTINE PV_MMT(A, B, C)
      IMPLICIT NONE
      DOUBLE PRECISION A(3,3), B(3,3), C(3,3)
      INTEGER I, J, K
      DO I = 1, 3
        DO J = 1, 3
          C(I,J) = 0.D0
          DO K = 1, 3
            C(I,J) = C(I,J) + A(I,K)*B(J,K)
          END DO
        END DO
      END DO
      RETURN
      END
      SUBROUTINE PV_DET3(A, D)
      IMPLICIT NONE
      DOUBLE PRECISION A(3,3), D
      D = A(1,1)*(A(2,2)*A(3,3) - A(2,3)*A(3,2))
     1  - A(1,2)*(A(2,1)*A(3,3) - A(2,3)*A(3,1))
     2  + A(1,3)*(A(2,1)*A(3,2) - A(2,2)*A(3,1))
      RETURN
      END
      SUBROUTINE PV_INV3(A, AI, IERR)
      IMPLICIT NONE
      DOUBLE PRECISION A(3,3), AI(3,3), D
      INTEGER IERR
      CALL PV_DET3(A, D)
      IF (ABS(D).LT.1.D-14) THEN
        IERR = 1
        RETURN
      END IF
      AI(1,1) =  (A(2,2)*A(3,3) - A(2,3)*A(3,2))/D
      AI(1,2) = -(A(1,2)*A(3,3) - A(1,3)*A(3,2))/D
      AI(1,3) =  (A(1,2)*A(2,3) - A(1,3)*A(2,2))/D
      AI(2,1) = -(A(2,1)*A(3,3) - A(2,3)*A(3,1))/D
      AI(2,2) =  (A(1,1)*A(3,3) - A(1,3)*A(3,1))/D
      AI(2,3) = -(A(1,1)*A(2,3) - A(1,3)*A(2,1))/D
      AI(3,1) =  (A(2,1)*A(3,2) - A(2,2)*A(3,1))/D
      AI(3,2) = -(A(1,1)*A(3,2) - A(1,2)*A(3,1))/D
      AI(3,3) =  (A(1,1)*A(2,2) - A(1,2)*A(2,1))/D
      RETURN
      END
      SUBROUTINE PV_V2M(V, A)
      IMPLICIT NONE
      DOUBLE PRECISION V(6), A(3,3)
      A(1,1) = V(1)
      A(2,2) = V(2)
      A(3,3) = V(3)
      A(1,2) = V(4)
      A(2,1) = V(4)
      A(1,3) = V(5)
      A(3,1) = V(5)
      A(2,3) = V(6)
      A(3,2) = V(6)
      RETURN
      END
      SUBROUTINE PV_M2V(A, V)
      IMPLICIT NONE
      DOUBLE PRECISION V(6), A(3,3)
      V(1) = A(1,1)
      V(2) = A(2,2)
      V(3) = A(3,3)
      V(4) = 0.5D0*(A(1,2) + A(2,1))
      V(5) = 0.5D0*(A(1,3) + A(3,1))
      V(6) = 0.5D0*(A(2,3) + A(3,2))
      RETURN
      END
      SUBROUTINE PV_ROT6(V, R)
      IMPLICIT NONE
      DOUBLE PRECISION V(6), R(3,3), A(3,3), B(3,3), C(3,3)
      CALL PV_V2M(V, A)
      CALL PV_MM(R, A, B)
      CALL PV_MMT(B, R, C)
      CALL PV_M2V(C, V)
      RETURN
      END
      SUBROUTINE PV_EXPM(A, E)
      IMPLICIT NONE
      DOUBLE PRECISION A(3,3), E(3,3), W(3), V(3,3), S(3,3)
      INTEGER I, J, K
      DO I = 1, 3
        DO J = 1, 3
          S(I,J) = 0.5D0*(A(I,J) + A(J,I))
        END DO
      END DO
      CALL PV_JACOBI(S, W, V)
      DO I = 1, 3
        DO J = 1, 3
          E(I,J) = 0.D0
          DO K = 1, 3
            E(I,J) = E(I,J) + EXP(W(K))*V(I,K)*V(J,K)
          END DO
        END DO
      END DO
      RETURN
      END
      SUBROUTINE PV_JACOBI(AIN, W, V)
      IMPLICIT NONE
      DOUBLE PRECISION AIN(3,3), W(3), V(3,3), A(3,3)
      DOUBLE PRECISION OFF, SCL, THETA, T, C, S, TAU, G, H
      DOUBLE PRECISION AP, AQ
      INTEGER I, J, K, IP, IQ, ITER
      DO I = 1, 3
        DO J = 1, 3
          A(I,J) = AIN(I,J)
          V(I,J) = 0.D0
        END DO
        V(I,I) = 1.D0
      END DO
      DO ITER = 1, 50
        OFF = A(1,2)**2 + A(1,3)**2 + A(2,3)**2
        SCL = A(1,1)**2 + A(2,2)**2 + A(3,3)**2 + 1.D-300
        IF (OFF.LE.1.D-30*SCL) GOTO 100
        DO IP = 1, 2
          DO IQ = IP+1, 3
            IF (ABS(A(IP,IQ)).GT.1.D-300) THEN
              THETA = (A(IQ,IQ) - A(IP,IP))/(2.D0*A(IP,IQ))
              T = SIGN(1.D0, THETA)/(ABS(THETA)
     1            + SQRT(THETA*THETA + 1.D0))
              C = 1.D0/SQRT(T*T + 1.D0)
              S = T*C
              TAU = S/(1.D0 + C)
              H = T*A(IP,IQ)
              A(IP,IP) = A(IP,IP) - H
              A(IQ,IQ) = A(IQ,IQ) + H
              A(IP,IQ) = 0.D0
              A(IQ,IP) = 0.D0
              DO K = 1, 3
                IF (K.NE.IP .AND. K.NE.IQ) THEN
                  G = A(K,IP)
                  H = A(K,IQ)
                  AP = G - S*(H + G*TAU)
                  AQ = H + S*(G - H*TAU)
                  A(K,IP) = AP
                  A(IP,K) = AP
                  A(K,IQ) = AQ
                  A(IQ,K) = AQ
                END IF
              END DO
              DO K = 1, 3
                G = V(K,IP)
                H = V(K,IQ)
                V(K,IP) = G - S*(H + G*TAU)
                V(K,IQ) = H + S*(G - H*TAU)
              END DO
            END IF
          END DO
        END DO
      END DO
  100 CONTINUE
      DO I = 1, 3
        W(I) = A(I,I)
      END DO
      RETURN
      END
