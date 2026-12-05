C ======================================================================
C     Mesh-motion reference of the layer removal verification
C     (11_plasticity/layerRemoval.py). The surface nodes move inwards
C     straight down (global -y, also at the end corner, where the
C     local normal is not defined) at the rate UREF given in
C     *ADAPTIVE MESH CONSTRAINT, TYPE=VELOCITY, USER. Abaqus smooths the
C     inner nodes and advects the state variables (plastic strain,
C     equivalent plastic strain, backstress) to the new points.
C ======================================================================
      SUBROUTINE UMESHMOTION(UREF,ULOCAL,NODE,NNDOF,
     &     LNODETYPE,ALOCAL,NDIM,TIME,DTIME,PNEWDT,
     &     KSTEP,KINC,KMESHSWEEP,JMATYP,JGVBLOCK)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION ULOCAL(NDIM),ALOCAL(NDIM,*),TIME(2)
      DIMENSION JMATYP(*),JGVBLOCK(*)
C
C     global velocity (0, -UREF) in the local directions ALOCAL(:,k)
      DO K = 1, NDIM
        ULOCAL(K) = ULOCAL(K) - UREF*ALOCAL(2,K)
      END DO
      RETURN
      END
C
C ======================================================================
      SUBROUTINE SIGINI(SIGMA,COORDS,NTENS,NCRDS,NOEL,NPT,LAYER,
     &     KSPT,LREBAR,NAMES)
C     Initial residual stress of the eigenstrain beam at every point,
C       sigma_xx = E' (a + b y - e(y)),  e = E0 (1 - (T - y)/D)^2 for
C       T - y < D, sigma_yy = 0, sigma_zz = nu sigma_xx, sigma_xy = 0,
C     with "E' a b E0 D T nu" read from sigini.txt. Abaqus does not
C     create stresses from an initial plastic strain, which is kept
C     only as an (advected) history variable.
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION SIGMA(NTENS),COORDS(NCRDS)
      CHARACTER*80 NAMES(2)
      DOUBLE PRECISION EPR, AA, BB, E0, DD, TT, PNU
      INTEGER IRD
      COMMON /SIGI/ EPR, AA, BB, E0, DD, TT, PNU, IRD
      CHARACTER*256 OUTDIR
      INTEGER LENOUT
C
      IF (IRD.NE.1) THEN
        CALL GETOUTDIR(OUTDIR,LENOUT)
        OPEN(68,FILE=OUTDIR(1:LENOUT)//'\sigini.txt',STATUS='OLD')
        READ(68,*) EPR, AA, BB, E0, DD, TT, PNU
        CLOSE(68)
        IRD = 1
      END IF
      Y = COORDS(2)
      Z = TT - Y
      EV = 0.D0
      IF (Z.LT.DD) EV = E0*(1.D0 - Z/DD)**2
      S = EPR*(AA + BB*Y - EV)
      DO I = 1, NTENS
        SIGMA(I) = 0.D0
      END DO
      SIGMA(1) = S
      SIGMA(3) = PNU*S
      RETURN
      END
