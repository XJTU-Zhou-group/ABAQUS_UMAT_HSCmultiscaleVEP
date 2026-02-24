C********************************TOP***************************
C     UMAT FOR ABAQUS/STANDARD
C     3D UD-composite viscoelastic-plastic model and 
C     3D isotropic viscoelastic-plastic model
C     published in Composite Structure in 2026
C     THIS CODE WAS DEVELOPED BY XIAOWEI YUE
C*******************************************************************
      
      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
      
      INCLUDE 'ABA_PARAM.INC'
      
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4JSTEP(4),
     5PSTRESS(NTENS),SDEV(6)
      DIMENSION DSTRES(6),D(3,3),VDSTRAN(6),HDSTRAN(6),SI1(6),SI2(6),
     1SI3(6),HJ1(6),HJ2(6),HJ3(6),RES(6),VSTRAN(6),HSTRAN(6),
     2VSTRESS(6),
     3SI1O(6),SI2O(6),SI3O(6),HJ1O(6),HJ2O(6),HJ3O(6),
     4SI4(6),SI5(6),SI6(6),SI7(6),SI8(6),SI9(6),
     5SI4O(6),SI5O(6),SI6O(6),SI7O(6),SI8O(6),SI9O(6),
     6HJ4(6),HJ5(6),HJ6(6),HJ7(6),HJ8(6),HJ9(6),
     7HJ4O(6),HJ5O(6),HJ6O(6),HJ7O(6),HJ8O(6),HJ9O(6)
      
      PARAMETER (ZERO=0.D0,ONE=1.D0,TWO=2.D0,THREE=3.D0,
     1 SIX=6.D0, NINE=9.D0, TOLER=1.D-20)
      
      INTEGER NProny,counter
      REAL*8 rhoi(7)
      REAL*8 C11inf,C12inf,C22inf,C23inf,C44inf,C55inf
      REAL*8 C11i(7),C12i(7),C22i(7),C23i(7),C44i(7),C55i(7)
      REAL*8 qold(NTENS,7),q(NTENS,7)
      REAL*8 f11,f22,f33
      REAL*8 f44,f55,f66
      REAL*8 C12RM, C22RM, C23RM, C55RM, C66RM
      REAL*8 depsilon(NTENS),epsilonE(NTENS),sigmaE(NTENS)
      REAL*8 STRESSOLD(NTENS),DPSTRAN(NTENS),DSTRESS(NTENS)
      REAL*8 DESTRAN(NTENS),PFDIR(NTENS),A44
      REAL*8 HISTR,A66,r,r0,p,p0,dp,YF,XYF,XRES,XPHI,XPHIDP,XPHIR,EQS
      
      REAL*8 GIN,GI,GII,GIII,GIV,GV,GVI,GVII,GVIII,GIX
      REAL*8 gtI,gtII,gtIII,gtIV,gtV,gtVI,gtVII,gtVIII,gtIX
      REAL*8 XKIN,XKI,XKII,XKIII,XKIV,XKV,XKVI,XKVII,XKVIII,XKIX
      REAL*8 xktI,xktII,xktIII,xktIV,xktV,xktVI,xktVII,xktVIII,xktIX
      REAL*8 RK,RN,VM,VZ,SIGY0,GRM,XKRM,XGT,XKT,XRK,XRN
      REAL*8 VMSTR, XSIGY0
      
      DO K=1,NTENS
          STRESSOLD(K)=STRESS(K)
      END DO  
      
      
      NProny=7
      DO I=1,NProny
          rhoi(I)=PROPS(I)
          C11i(I)=PROPS(8+I)
          C12i(I)=PROPS(16+I)
          C22i(I)=PROPS(24+I)
          C23i(I)=PROPS(32+I)
          C44i(I)=PROPS(40+I)
          C55i(I)=PROPS(48+I)
      END DO
      
      C11inf=PROPS(8)
      C12inf=PROPS(16)
      C22inf=PROPS(24)
      C23inf=PROPS(32)
      C44inf=PROPS(40)
      C55inf=PROPS(48)
      
      A66=PROPS(56)
      SIGY0=PROPS(57)
      RK = PROPS(58)
      RN = PROPS(59)
      A44=PROPS(60)
      
      GIN = PROPS(1+60)
      GI = PROPS(2+60)
      GII = PROPS(3+60)
      GIII = PROPS(4+60)
      GIV = PROPS(5+60)
      GV = PROPS(6+60)
      GVI = PROPS(7+60)
      GVII = PROPS(8+60)
      GVIII = PROPS(9+60)
      GIX = PROPS(10+60)
      gtI = PROPS(11+60)
      gtII = PROPS(12+60)
      gtIII = PROPS(13+60)
      gtIV = PROPS(14+60)
      gtV = PROPS(15+60)
      gtVI = PROPS(16+60)
      gtVII = PROPS(17+60)
      gtVIII = PROPS(18+60)
      gtIX = PROPS(19+60)
      XKIN = PROPS(20+60)
      XKI = PROPS(21+60)
      XKII = PROPS(22+60)
      XKIII = PROPS(23+60)
      XKIV = PROPS(24+60)
      XKV = PROPS(25+60)
      XKVI = PROPS(26+60)
      XKVII = PROPS(27+60)
      XKVIII = PROPS(28+60)
      XKIX = PROPS(29+60)      
      xktI = PROPS(30+60)
      xktII = PROPS(31+60)
      xktIII = PROPS(32+60)
      xktIV = PROPS(33+60)
      xktV = PROPS(34+60)
      xktVI = PROPS(35+60)
      xktVII = PROPS(36+60)
      xktVIII = PROPS(37+60)
      xktIX = PROPS(38+60)      
      XRK = PROPS(39+60)
      XRN = PROPS(40+60)
      XSIGY0 = PROPS(41+60)
      
      IF (PROPS(102).EQ.1)THEN
      
      counter=1
      
      DO J=1,NTENS
          DO I=1,NProny
              qold(J,I)=STATEV(counter)
              counter=counter+1
          END DO
      END DO
      
      
      DO I=1,NTENS
          DO J=1,NTENS
              DDSDDE(I,J)=0.0
          END DO
      END DO
      
      DO I=1,NProny
          DDSDDE(1,1)=DDSDDE(1,1)+
     1    C11i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          DDSDDE(1,2)=DDSDDE(1,2)+
     1    C12i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          DDSDDE(2,2)=DDSDDE(2,2)+
     1    C22i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          DDSDDE(2,3)=DDSDDE(2,3)+
     1    C23i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          DDSDDE(5,5)=DDSDDE(5,5)+
     1    C55i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          DDSDDE(6,6)=DDSDDE(6,6)+
     1    C44i(I)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
      END DO
      
      DDSDDE(1,1)=DDSDDE(1,1)+C11inf
      DDSDDE(1,2)=DDSDDE(1,2)+C12inf      
      DDSDDE(2,2)=DDSDDE(2,2)+C22inf
      DDSDDE(2,3)=DDSDDE(2,3)+C23inf
      DDSDDE(5,5)=DDSDDE(5,5)+C55inf
      DDSDDE(6,6)=DDSDDE(6,6)+C44inf
      
      DDSDDE(1,3)=DDSDDE(1,2)
      DDSDDE(2,1)=DDSDDE(1,2)
      DDSDDE(3,1)=DDSDDE(1,3)
      DDSDDE(3,2)=DDSDDE(2,3)
      DDSDDE(3,3)=DDSDDE(2,2)
      DDSDDE(4,4)=DDSDDE(5,5)      
      
      C12RM=DDSDDE(1,2)
      C22RM=DDSDDE(2,2)
      C23RM=DDSDDE(2,3)
      C55RM=DDSDDE(5,5)
      C66RM=DDSDDE(6,6)
  
      
      depsilon(1)=DSTRAN(1)
      depsilon(2)=DSTRAN(2)
      depsilon(3)=DSTRAN(3)
      depsilon(4)=DSTRAN(4)
      depsilon(5)=DSTRAN(5)
      depsilon(6)=DSTRAN(6)
      epsilonE(1)=STRAN(1)+DSTRAN(1)
      epsilonE(2)=STRAN(2)+DSTRAN(2)
      epsilonE(3)=STRAN(3)+DSTRAN(3)
      epsilonE(4)=STRAN(4)+DSTRAN(4)
      epsilonE(5)=STRAN(5)+DSTRAN(5)
      epsilonE(6)=STRAN(6)+DSTRAN(6)
      
      
      DO J=1,NTENS
          DO I=1,NProny
              q(J,I)=EXP(-DTIME/rhoi(I))*qold(J,I)+
     1        DSTRAN(J)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          END DO
      END DO
      
      f11=0
      f22=0
      f33=0
      f44=0
      f55=0
      f66=0
      
      DO I=1,NProny
          f11=f11+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(1,I)*C11i(I)+qold(2,I)*C12i(I)+qold(3,I)*C12i(I))
          f22=f22+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(1,I)*C12i(I)+qold(2,I)*C22i(I)+qold(3,I)*C23i(I))
          f33=f33+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(1,I)*C12i(I)+qold(2,I)*C23i(I)+qold(3,I)*C22i(I))
          f44=f44+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(4,I)*C55i(I))
          f55=f55+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(5,I)*C55i(I))
          f66=f66+(EXP(-DTIME/rhoi(I))-ONE)*
     1    (qold(6,I)*C44i(I))
      END DO
      
      DO K1 = 1,NTENS
          DO K2 = 1,NTENS
              STRESS(K1)=STRESS(K1)+DDSDDE(K1,K2)*DSTRAN(K2)
          END DO
      END DO
      
      
      STRESS(1)=STRESS(1)+f11
      STRESS(2)=STRESS(2)+f22
      STRESS(3)=STRESS(3)+f33
      STRESS(4)=STRESS(4)+f44
      STRESS(5)=STRESS(5)+f55
      STRESS(6)=STRESS(6)+f66
      
      p = STATEV(43)
      r = STATEV(44)   

      HISTR=0.0D0
      HISTR=DSQRT((THREE/TWO)*(((STRESS(2)-STRESS(3))**(TWO))+
     1 TWO*A44*STRESS(6)*STRESS(6)+TWO*A66*(STRESS(4)*STRESS(4)+
     2 STRESS(5)*STRESS(5))))
      
      PFDIR(1)=ZERO
      PFDIR(2)=(THREE/TWO)*(STRESS(2)-STRESS(3))/HISTR
      PFDIR(3)=(THREE/TWO)*(STRESS(3)-STRESS(2))/HISTR
      PFDIR(4)=THREE*A66*STRESS(4)/HISTR
      PFDIR(5)=THREE*A66*STRESS(5)/HISTR
      PFDIR(6)=THREE*A44*STRESS(6)/HISTR
      
      YF = HISTR - r - SIGY0
      
      IF (YF.GT.0.)THEN
      
          r0=r
          p0=p
          dp=1.E-5
          DO KNEW=1,10
!              XYF=VMSTR-(THREE*GRM*dp)-r0-SIGY0
!              XPHI=(SIGY0/VZ)*((XYF/SIGY0)**VM)
!              XPHIDP=(-THREE*GRM*VM/VZ)*((XYF/SIGY0)**(VM-ONE))
!              XPHIR=(-VM/VZ)*((XYF/SIGY0)**(VM-ONE))
!              XRES=XPHI-(dp/DTIME)
!              DEQPL=XRES/(((ONE/DTIME)-XPHIDP)-XPHIR*RN*RK*
!     1        (p0**(RN-ONE)))
!              dp=dp+DEQPL
!              p=p0+dp
!              r=RK*(p**RN)
              XRES=HISTR-(THREE*C55RM*A66*dp)-r-SIGY0
              dp=dp+(XRES/(THREE*C55RM*A66+RK*RN*(p0**(RN-ONE))))
              p=p0+dp
              r=RK*(p**RN)
              IF(ABS(XRES).LT.TOLER) GOTO 10
          END DO
10        CONTINUE
    
      DPSTRAN(1)=ZERO
      DPSTRAN(2)=dp*PFDIR(2)
      DPSTRAN(3)=dp*PFDIR(3)
      DPSTRAN(4)=dp*PFDIR(4)
      DPSTRAN(5)=dp*PFDIR(5)
      DPSTRAN(6)=dp*PFDIR(6)
      
      STRESS(1)=STRESS(1)-(C12RM*DPSTRAN(2)+C13RM*DPSTRAN(3))
      STRESS(2)=STRESS(2)-(C22RM*DPSTRAN(2)+C23RM*DPSTRAN(3))
      STRESS(3)=STRESS(3)-(C23RM*DPSTRAN(2)+C22RM*DPSTRAN(3))      
      STRESS(4)=STRESS(4)-(C55RM*DPSTRAN(4))
      STRESS(5)=STRESS(5)-(C55RM*DPSTRAN(5))
      STRESS(6)=STRESS(6)-(C66RM*DPSTRAN(6))
      
      DESTRAN(1)=DSTRAN(1)-DPSTRAN(1)
      DESTRAN(2)=DSTRAN(2)-DPSTRAN(2)
      DESTRAN(3)=DSTRAN(3)-DPSTRAN(3)
      DESTRAN(4)=DSTRAN(4)-DPSTRAN(4)
      DESTRAN(5)=DSTRAN(5)-DPSTRAN(5)
      DESTRAN(6)=DSTRAN(6)-DPSTRAN(6)
      
      DO J=1,NTENS
          DO I=1,NProny
              q(J,I)=EXP(-DTIME/rhoi(I))*qold(J,I)+
     1        DESTRAN(J)*(1-EXP(-DTIME/rhoi(I)))/(DTIME/rhoi(I))
          END DO
      END DO      
      
      STATEV(43) = p
      STATEV(44) = r
      
      END IF
      
      counter=1
      DO J=1,NTENS
          DO I=1,NProny
              STATEV(counter)=q(J,I)
              counter=counter+1
          END DO
      END DO      
      
      
      SSE=0.0
      SCD=0.0
      SPD=0.0
      
      ELSE IF (PROPS(102).EQ.2) THEN
      
      DO K=1,6
          STRESSOLD(K)=STRESS(K)
      END DO
      
      GRM = STATEV(113+44)
      XKRM = STATEV(114+44)
      
      
      GRM = GIN+(GI*(gtI/DTIME)*(ONE-exp(-(DTIME/gtI)))+
     1GII*(gtII/DTIME)*(ONE-exp(-(DTIME/gtII)))+
     2GIII*(gtIII/DTIME)*(ONE-exp(-(DTIME/gtIII)))+
     3GIV*(gtIV/DTIME)*(ONE-exp(-(DTIME/gtIV)))+
     4GV*(gtV/DTIME)*(ONE-exp(-(DTIME/gtV)))+
     5GVI*(gtVI/DTIME)*(ONE-exp(-(DTIME/gtVI)))+
     6GVII*(gtVII/DTIME)*(ONE-exp(-(DTIME/gtVII)))+
     7GVIII*(gtVIII/DTIME)*(ONE-exp(-(DTIME/gtVIII)))+ 
     8GIX*(gtIX/DTIME)*(ONE-exp(-(DTIME/gtIX))))
      
      XKRM = XKIN+(XKI*(xktI/DTIME)*(ONE-exp(-(DTIME/xktI)))+
     1XKII*(xktII/DTIME)*(ONE-exp(-(DTIME/xktII)))+
     2XKIII*(xktIII/DTIME)*(ONE-exp(-(DTIME/xktIII)))+
     3XKIV*(xktIV/DTIME)*(ONE-exp(-(DTIME/xktIV)))+
     4XKV*(xktV/DTIME)*(ONE-exp(-(DTIME/xktV)))+
     5XKVI*(xktVI/DTIME)*(ONE-exp(-(DTIME/xktVI)))+
     6XKVII*(xktVII/DTIME)*(ONE-exp(-(DTIME/xktVII)))+
     7XKVIII*(xktVIII/DTIME)*(ONE-exp(-(DTIME/xktVIII)))+
     8XKIX*(xktIX/DTIME)*(ONE-exp(-(DTIME/xktIX))))
      
      CURRTIME = TIME(2) + DTIME
      
      XGT = STATEV(111+44)
      XKT = STATEV(112+44)
      
      XGT = GIN+GI*exp(-(CURRTIME/gtI))+GII*exp(-(CURRTIME/gtII))+
     1GIII*exp(-(CURRTIME/gtIII))+GIV*exp(-(CURRTIME/gtIV))+
     2GV*exp(-(CURRTIME/gtV))+GVI*exp(-(CURRTIME/gtVI))+
     3GVII*exp(-(CURRTIME/gtVII))+GVIII*exp(-(CURRTIME/gtVIII))+
     4GIX*exp(-(CURRTIME/gtIX))
      
      XKT = XKIN+XKI*exp(-(CURRTIME/xktI))+XKII*exp(-(CURRTIME/xktII))+
     1XKIII*exp(-(CURRTIME/xktIII))+XKIV*exp(-(CURRTIME/xktIV))+
     2XKV*exp(-(CURRTIME/xktV))+XKVI*exp(-(CURRTIME/xktVI))+
     3XKVII*exp(-(CURRTIME/xktVII))+XKVIII*exp(-(CURRTIME/xktVIII))+
     4XKIX*exp(-(CURRTIME/xktIX))
      
      DO K1 = 1,3
          DO K2 = 1,3
              DDSDDE(K2,K1) = 0.0D0
          END DO
      END DO
      
      DO K1 = 1,3
          DO K2 = 1,3
              DDSDDE(K2,K1) = (-TWO/THREE)*GRM+XKRM
          END DO
          DDSDDE(K1,K1) = TWO*(TWO/THREE)*GRM+XKRM
      END DO
      
      DDSDDE(4,4)=GRM
      DDSDDE(5,5)=GRM
      DDSDDE(6,6)=GRM
      
      DO K = 1,3
          VDSTRAN(K)=DSTRAN(K)-((ONE/THREE)*
     1    (DSTRAN(1)+DSTRAN(2)+DSTRAN(3)))
      END DO
      VDSTRAN(4)=DSTRAN(4)
      VDSTRAN(5)=DSTRAN(5)
      VDSTRAN(6)=DSTRAN(6)
      
      DO K = 1,3
          HDSTRAN(K)=(ONE/THREE)*(DSTRAN(1)+DSTRAN(2)+DSTRAN(3))
      END DO
      HDSTRAN(4)=0.0D0
      HDSTRAN(5)=0.0D0
      HDSTRAN(6)=0.0D0
      
      DO K = 1,3
          VSTRAN(K)=STRAN(K)-((ONE/THREE)*
     1    (STRAN(1)+STRAN(2)+STRAN(3)))
      END DO
      VSTRAN(4)=STRAN(4)
      VSTRAN(5)=STRAN(5)
      VSTRAN(6)=STRAN(6)
      
      DO K = 1,3
          HSTRAN(K)=(ONE/THREE)*(STRAN(1)+STRAN(2)+STRAN(3))
      END DO
      HSTRAN(4)=0.0D0
      HSTRAN(5)=0.0D0
      HSTRAN(6)=0.0D0

C     DETERMINE SI1,SI2,SI3,HJ1,HJ2,HJ3      
      
      DO K= 1,6      
          SI1O(K)=STATEV(K+44)
          SI2O(K)=STATEV(K+6+44)
          SI3O(K)=STATEV(K+12+44)
          SI4O(K)=STATEV(K+18+44)
          SI5O(K)=STATEV(K+24+44)
          SI6O(K)=STATEV(K+30+44)
          SI7O(K)=STATEV(K+36+44)
          SI8O(K)=STATEV(K+42+44)
          SI9O(K)=STATEV(K+48+44)
          HJ1O(K)=STATEV(K+54+44)
          HJ2O(K)=STATEV(K+60+44)
          HJ3O(K)=STATEV(K+66+44)          
          HJ4O(K)=STATEV(K+72+44)
          HJ5O(K)=STATEV(K+78+44)
          HJ6O(K)=STATEV(K+84+44)          
          HJ7O(K)=STATEV(K+90+44)
          HJ8O(K)=STATEV(K+96+44)
          HJ9O(K)=STATEV(K+102+44)
      END DO
      
      DO K = 1,6
          SI1(K)=SI1O(K)*(exp(-DTIME/gtI))+
     1    TWO*GI*(gtI/DTIME)*(ONE-exp(-DTIME/gtI))*VDSTRAN(K)
          
          SI2(K)=SI2O(K)*(exp(-DTIME/gtII))+
     1    TWO*GII*(gtII/DTIME)*(ONE-exp(-DTIME/gtII))*VDSTRAN(K)
          
          SI3(K)=SI3O(K)*(exp(-DTIME/gtIII))+
     1    TWO*GIII*(gtIII/DTIME)*(ONE-exp(-DTIME/gtIII))*VDSTRAN(K)
          
          SI4(K)=SI4O(K)*(exp(-DTIME/gtIV))+
     1    TWO*GIV*(gtIV/DTIME)*(ONE-exp(-DTIME/gtIV))*VDSTRAN(K)
          
          SI5(K)=SI5O(K)*(exp(-DTIME/gtV))+
     1    TWO*GV*(gtV/DTIME)*(ONE-exp(-DTIME/gtV))*VDSTRAN(K)
          
          SI6(K)=SI6O(K)*(exp(-DTIME/gtVI))+
     1    TWO*GVI*(gtVI/DTIME)*(ONE-exp(-DTIME/gtVI))*VDSTRAN(K)
          
          SI7(K)=SI7O(K)*(exp(-DTIME/gtVII))+
     1    TWO*GVII*(gtVII/DTIME)*(ONE-exp(-DTIME/gtVII))*VDSTRAN(K)
          
          SI8(K)=SI8O(K)*(exp(-DTIME/gtVIII))+
     1    TWO*GVIII*(gtVIII/DTIME)*(ONE-exp(-DTIME/gtVIII))*VDSTRAN(K)
          
          SI9(K)=SI9O(K)*(exp(-DTIME/gtIX))+
     1    TWO*GIX*(gtIX/DTIME)*(ONE-exp(-DTIME/gtIX))*VDSTRAN(K)
          
          HJ1(K)=HJ1O(K)*(exp(-DTIME/xktI))+
     1    THREE*XKI*(xktI/DTIME)*(ONE-exp(-DTIME/xktI))*HDSTRAN(K)
          
          HJ2(K)=HJ2O(K)*(exp(-DTIME/xktII))+
     1    THREE*XKII*(xktII/DTIME)*(ONE-exp(-DTIME/xktII))*HDSTRAN(K)
          
          HJ3(K)=HJ3O(K)*(exp(-DTIME/xktIII))+
     1    THREE*XKIII*(xktIII/DTIME)*(ONE-exp(-DTIME/xktIII))*HDSTRAN(K)
          
          HJ4(K)=HJ4O(K)*(exp(-DTIME/xktIV))+
     1    THREE*XKIV*(xktIV/DTIME)*(ONE-exp(-DTIME/xktIV))*HDSTRAN(K)
          
          HJ5(K)=HJ5O(K)*(exp(-DTIME/xktV))+
     1    THREE*XKV*(xktV/DTIME)*(ONE-exp(-DTIME/xktV))*HDSTRAN(K)
          
          HJ6(K)=HJ6O(K)*(exp(-DTIME/xktVI))+
     1    THREE*XKVI*(xktVI/DTIME)*(ONE-exp(-DTIME/xktVI))*HDSTRAN(K)
          
          HJ7(K)=HJ7O(K)*(exp(-DTIME/xktVII))+
     1    THREE*XKVII*(xktVII/DTIME)*(ONE-exp(-DTIME/xktVII))*HDSTRAN(K)
          
          HJ8(K)=HJ8O(K)*(exp(-DTIME/xktVIII))+
     1    THREE*XKVIII*(xktVIII/DTIME)*(ONE-exp(-DTIME/xktVIII))*
     2    HDSTRAN(K)
          
          HJ9(K)=HJ9O(K)*(exp(-DTIME/xktIX))+
     1    THREE*XKIX*(xktIX/DTIME)*(ONE-exp(-DTIME/xktIX))*HDSTRAN(K)
      END DO

      
      DO K1 = 1,NTENS
         DO K2 = 1,NTENS
              STRESS(K1)=STRESS(K1)+DDSDDE(K1,K2)*DSTRAN(K2)
          END DO
          STRESS(K1)=STRESS(K1)
     1    +SI1O(K1)*(exp(-DTIME/gtI)-ONE)
     1    +SI2O(K1)*(exp(-DTIME/gtII)-ONE)
     1    +SI3O(K1)*(exp(-DTIME/gtIII)-ONE)
     1    +SI4O(K1)*(exp(-DTIME/gtIV)-ONE)
     1    +SI5O(K1)*(exp(-DTIME/gtV)-ONE)
     1    +SI6O(K1)*(exp(-DTIME/gtVI)-ONE)          
     1    +SI7O(K1)*(exp(-DTIME/gtVII)-ONE)
     1    +SI8O(K1)*(exp(-DTIME/gtVIII)-ONE)
     1    +SI9O(K1)*(exp(-DTIME/gtIX)-ONE)          
     2    +HJ1O(K1)*(exp(-DTIME/xktI)-ONE)
     2    +HJ2O(K1)*(exp(-DTIME/xktII)-ONE)
     2    +HJ3O(K1)*(exp(-DTIME/xktIII)-ONE)          
     2    +HJ4O(K1)*(exp(-DTIME/xktIV)-ONE)
     2    +HJ5O(K1)*(exp(-DTIME/xktV)-ONE)
     2    +HJ6O(K1)*(exp(-DTIME/xktVI)-ONE)          
     2    +HJ7O(K1)*(exp(-DTIME/xktVII)-ONE)
     2    +HJ8O(K1)*(exp(-DTIME/xktVIII)-ONE)
     2    +HJ9O(K1)*(exp(-DTIME/xktIX)-ONE)          
      END DO

      DO K = 1,3
          VSTRESS(K)=STRESS(K)-((ONE/THREE)*
     1    (STRESS(1)+STRESS(2)+STRESS(3)))
      END DO
      VSTRESS(4)=STRESS(4)
      VSTRESS(5)=STRESS(5)
      VSTRESS(6)=STRESS(6)
           
      VMSTR = 0.0D0
      
      DO K = 1,6
          VMSTR=VMSTR+VSTRESS(K)*VSTRESS(K)
      END DO
      
      DO K = 4,6
          VMSTR=VMSTR+VSTRESS(K)*VSTRESS(K)
      END DO
      
      VMSTR=DSQRT((THREE/TWO)*VMSTR)
      
      DO K = 1,6
          PFDIR(K)=VSTRESS(K)/VMSTR
      END DO
      
      p = STATEV(109+44)
      r = STATEV(110+44)
      
      YF = VMSTR - r - XSIGY0
      
      IF (YF.GT.0.)THEN
      
          r0=r
          p0=p
          dp=1.D-10
          DO KNEW=1,10
!              XYF=VMSTR-(THREE*GRM*dp)-r0-SIGY0
!              XPHI=(SIGY0/VZ)*((XYF/SIGY0)**VM)
!              XPHIDP=(-THREE*GRM*VM/VZ)*((XYF/SIGY0)**(VM-ONE))
!              XPHIR=(-VM/VZ)*((XYF/SIGY0)**(VM-ONE))
!              XRES=XPHI-(dp/DTIME)
!              DEQPL=XRES/(((ONE/DTIME)-XPHIDP)-XPHIR*RN*RK*
!     1        (p0**(RN-ONE)))
!              dp=dp+DEQPL
!              p=p0+dp
!              r=RK*(p**RN)
              XRES=VMSTR-(THREE*GRM*dp)-r-XSIGY0
              dp=dp+(XRES/(THREE*GRM+XRK*XRN*(p0**(XRN-ONE))))
              p=p0+dp
              r=XRK*(p**XRN)
              IF(ABS(XRES).LT.TOLER) GOTO 20
          END DO
20        CONTINUE
      
      
      DO K = 1,3
          DPSTRAN(K)=(THREE/TWO)*dp*PFDIR(K)
      END DO
      DPSTRAN(4)=TWO*(THREE/TWO)*dp*PFDIR(4)
      DPSTRAN(5)=TWO*(THREE/TWO)*dp*PFDIR(5)
      DPSTRAN(6)=TWO*(THREE/TWO)*dp*PFDIR(6)

      DO K = 1,6
          STRESS(K)=STRESS(K)-TWO*(GRM)
     1    *(THREE/TWO)*PFDIR(K)*dp
      END DO
      

      DO K=1,6
          DESTRAN(K)=DSTRAN(K)-DPSTRAN(K)
      END DO
              
      DO K = 1,3
          VDSTRAN(K)=DESTRAN(K)-((ONE/THREE)*
     1    (DESTRAN(1)+DESTRAN(2)+DESTRAN(3)))
      END DO
      VDSTRAN(4)=DESTRAN(4)
      VDSTRAN(5)=DESTRAN(5)
      VDSTRAN(6)=DESTRAN(6)
      
      DO K = 1,3
          HDSTRAN(K)=(ONE/THREE)*(DESTRAN(1)+DESTRAN(2)+DESTRAN(3))
      END DO
      HDSTRAN(4)=0.0D0
      HDSTRAN(5)=0.0D0
      HDSTRAN(6)=0.0D0
       
     
      DO K = 1,6
          SI1(K)=SI1O(K)*(exp(-DTIME/gtI))+
     1    TWO*GI*(gtI/DTIME)*(ONE-exp(-DTIME/gtI))*VDSTRAN(K)
          
          SI2(K)=SI2O(K)*(exp(-DTIME/gtII))+
     1    TWO*GII*(gtII/DTIME)*(ONE-exp(-DTIME/gtII))*VDSTRAN(K)
          
          SI3(K)=SI3O(K)*(exp(-DTIME/gtIII))+
     1    TWO*GIII*(gtIII/DTIME)*(ONE-exp(-DTIME/gtIII))*VDSTRAN(K)
          
          SI4(K)=SI4O(K)*(exp(-DTIME/gtIV))+
     1    TWO*GIV*(gtIV/DTIME)*(ONE-exp(-DTIME/gtIV))*VDSTRAN(K)
          
          SI5(K)=SI5O(K)*(exp(-DTIME/gtV))+
     1    TWO*GV*(gtV/DTIME)*(ONE-exp(-DTIME/gtV))*VDSTRAN(K)
          
          SI6(K)=SI6O(K)*(exp(-DTIME/gtVI))+
     1    TWO*GVI*(gtVI/DTIME)*(ONE-exp(-DTIME/gtVI))*VDSTRAN(K)
          
          SI7(K)=SI7O(K)*(exp(-DTIME/gtVII))+
     1    TWO*GVII*(gtVII/DTIME)*(ONE-exp(-DTIME/gtVII))*VDSTRAN(K)
          
          SI8(K)=SI8O(K)*(exp(-DTIME/gtVIII))+
     1    TWO*GVIII*(gtVIII/DTIME)*(ONE-exp(-DTIME/gtVIII))*VDSTRAN(K)
          
          SI9(K)=SI9O(K)*(exp(-DTIME/gtIX))+
     1    TWO*GIX*(gtIX/DTIME)*(ONE-exp(-DTIME/gtIX))*VDSTRAN(K)
          
          HJ1(K)=HJ1O(K)*(exp(-DTIME/xktI))+
     1    THREE*XKI*(xktI/DTIME)*(ONE-exp(-DTIME/xktI))*HDSTRAN(K)
          
          HJ2(K)=HJ2O(K)*(exp(-DTIME/xktII))+
     1    THREE*XKII*(xktII/DTIME)*(ONE-exp(-DTIME/xktII))*HDSTRAN(K)
          
          HJ3(K)=HJ3O(K)*(exp(-DTIME/xktIII))+
     1    THREE*XKIII*(xktIII/DTIME)*(ONE-exp(-DTIME/xktIII))*HDSTRAN(K)
          
          HJ4(K)=HJ4O(K)*(exp(-DTIME/xktIV))+
     1    THREE*XKIV*(xktIV/DTIME)*(ONE-exp(-DTIME/xktIV))*HDSTRAN(K)
          
          HJ5(K)=HJ5O(K)*(exp(-DTIME/xktV))+
     1    THREE*XKV*(xktV/DTIME)*(ONE-exp(-DTIME/xktV))*HDSTRAN(K)
          
          HJ6(K)=HJ6O(K)*(exp(-DTIME/xktVI))+
     1    THREE*XKVI*(xktVI/DTIME)*(ONE-exp(-DTIME/xktVI))*HDSTRAN(K)
          
          HJ7(K)=HJ7O(K)*(exp(-DTIME/xktVII))+
     1    THREE*XKVII*(xktVII/DTIME)*(ONE-exp(-DTIME/xktVII))*HDSTRAN(K)
          
          HJ8(K)=HJ8O(K)*(exp(-DTIME/xktVIII))+
     1    THREE*XKVIII*(xktVIII/DTIME)*(ONE-exp(-DTIME/xktVIII))*
     2    HDSTRAN(K)
          
          HJ9(K)=HJ9O(K)*(exp(-DTIME/xktIX))+
     1    THREE*XKIX*(xktIX/DTIME)*(ONE-exp(-DTIME/xktIX))*HDSTRAN(K)
      END DO
!
!      
!      DO K1 = 1,NTENS
!         DO K2 = 1,NTENS
!              STRESS(K1)=STRESSOLD(K1)+DDSDDE(K1,K2)*DESTRAN(K2)
!          END DO
!          STRESS(K1)=STRESS(K1)
!     1    +SI1O(K1)*(exp(-DTIME/gtI)-ONE)
!     1    +SI2O(K1)*(exp(-DTIME/gtII)-ONE)
!     1    +SI3O(K1)*(exp(-DTIME/gtIII)-ONE)
!     2    +HJ1O(K1)*(exp(-DTIME/xktI)-ONE)
!     3    +HJ2O(K1)*(exp(-DTIME/xktII)-ONE)
!     3    +HJ3O(K1)*(exp(-DTIME/xktIII)-ONE)
!      END DO     
          
   
      
      STATEV(109+44) = p
      STATEV(110+44) = r


      END IF
      

      DO K= 1,6      
          STATEV(K+44)=SI1(K)
          STATEV(K+6+44)=SI2(K)
          STATEV(K+12+44)=SI3(K)
          STATEV(K+18+44)=SI4(K)
          STATEV(K+24+44)=SI5(K)
          STATEV(K+30+44)=SI6(K)
          STATEV(K+36+44)=SI7(K)
          STATEV(K+42+44)=SI8(K)
          STATEV(K+48+44)=SI9(K)
          STATEV(K+54+44)=HJ1(K)
          STATEV(K+60+44)=HJ2(K)
          STATEV(K+66+44)=HJ3(K)
          STATEV(K+72+44)=HJ4(K)
          STATEV(K+78+44)=HJ5(K)
          STATEV(K+84+44)=HJ6(K)
          STATEV(K+90+44)=HJ7(K)
          STATEV(K+96+44)=HJ8(K)
          STATEV(K+102+44)=HJ9(K)
      END DO      
      
      
      
      
      
      
      
      
      
      
      STATEV(111+44) = XGT
      STATEV(112+44) = XKT
      STATEV(113+44) = GRM
      STATEV(114+44) = XKRM
      
      
      END IF
      
      RETURN
      END
