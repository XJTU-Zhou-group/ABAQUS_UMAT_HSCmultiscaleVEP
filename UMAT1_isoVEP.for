C********************************TOP***************************
C     UMAT FOR ABAQUS/STANDARD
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
     5PSTRESS(NTENS),SDEV(6),DSTRESS(6)
      DIMENSION DSTRES(6),D(3,3),VDSTRAN(6),HDSTRAN(6),SI1(6),SI2(6),
     1SI3(6),HJ1(6),HJ2(6),HJ3(6),RES(6),VSTRAN(6),HSTRAN(6),DPSTRAN(6),
     2DESTRAN(6),VSTRESS(6),PFDIR(6),STRESSOLD(6),
     3SI1O(6),SI2O(6),SI3O(6),HJ1O(6),HJ2O(6),HJ3O(6),
     4SI4(6),SI5(6),SI6(6),SI7(6),SI8(6),SI9(6),
     5SI4O(6),SI5O(6),SI6O(6),SI7O(6),SI8O(6),SI9O(6),
     6HJ4(6),HJ5(6),HJ6(6),HJ7(6),HJ8(6),HJ9(6),
     7HJ4O(6),HJ5O(6),HJ6O(6),HJ7O(6),HJ8O(6),HJ9O(6)
      
      PARAMETER (ZERO=0.D0,ONE=1.D0,TWO=2.D0,THREE=3.D0,
     1 SIX=6.D0, NINE=9.D0, TOLER=1.D-20)

      REAL*8 GIN,GI,GII,GIII,GIV,GV,GVI,GVII,GVIII,GIX
      REAL*8 gtI,gtII,gtIII,gtIV,gtV,gtVI,gtVII,gtVIII,gtIX
      REAL*8 XKIN,XKI,XKII,XKIII,XKIV,XKV,XKVI,XKVII,XKVIII,XKIX
      REAL*8 xktI,xktII,xktIII,xktIV,xktV,xktVI,xktVII,xktVIII,xktIX
      REAL*8 RK,RN,VM,VZ,SIGY0,GRM,XKRM,XGT,XKT,p,r
      REAL*8 VMSTR,dp,p0,r0
           
      
      GIN = PROPS(1)
      GI = PROPS(2)
      GII = PROPS(3)
      GIII = PROPS(4)
      GIV = PROPS(5)
      GV = PROPS(6)
      GVI = PROPS(7)
      GVII = PROPS(8)
      GVIII = PROPS(9)
      GIX = PROPS(10)
      gtI = PROPS(11)
      gtII = PROPS(12)
      gtIII = PROPS(13)
      gtIV = PROPS(14)
      gtV = PROPS(15)
      gtVI = PROPS(16)
      gtVII = PROPS(17)
      gtVIII = PROPS(18)
      gtIX = PROPS(19)
      XKIN = PROPS(20)
      XKI = PROPS(21)
      XKII = PROPS(22)
      XKIII = PROPS(23)
      XKIV = PROPS(24)
      XKV = PROPS(25)
      XKVI = PROPS(26)
      XKVII = PROPS(27)
      XKVIII = PROPS(28)
      XKIX = PROPS(29)      
      xktI = PROPS(30)
      xktII = PROPS(31)
      xktIII = PROPS(32)
      xktIV = PROPS(33)
      xktV = PROPS(34)
      xktVI = PROPS(35)
      xktVII = PROPS(36)
      xktVIII = PROPS(37)
      xktIX = PROPS(38)      
      RK = PROPS(39)
      RN = PROPS(40)
      VM = PROPS(41)
      VZ = PROPS(42)
      SIGY0 = PROPS(43)
      
      DO K=1,6
          STRESSOLD(K)=STRESS(K)
      END DO
      
      GRM = STATEV(113)
      XKRM = STATEV(114)
      
      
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
      
      XGT = STATEV(111)
      XKT = STATEV(112)
      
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
          SI1O(K)=STATEV(K)
          SI2O(K)=STATEV(K+6)
          SI3O(K)=STATEV(K+12)
          SI4O(K)=STATEV(K+18)
          SI5O(K)=STATEV(K+24)
          SI6O(K)=STATEV(K+30)
          SI7O(K)=STATEV(K+36)
          SI8O(K)=STATEV(K+42)
          SI9O(K)=STATEV(K+48)
          HJ1O(K)=STATEV(K+54)
          HJ2O(K)=STATEV(K+60)
          HJ3O(K)=STATEV(K+66)          
          HJ4O(K)=STATEV(K+72)
          HJ5O(K)=STATEV(K+78)
          HJ6O(K)=STATEV(K+84)          
          HJ7O(K)=STATEV(K+90)
          HJ8O(K)=STATEV(K+96)
          HJ9O(K)=STATEV(K+102)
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
      
      p = STATEV(109)
      r = STATEV(110)
      
      YF = VMSTR - r - SIGY0
      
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
              XRES=VMSTR-(THREE*GRM*dp)-r-SIGY0
              dp=dp+(XRES/(THREE*GRM+RK*RN*(p0**(RN-ONE))))
              p=p0+dp
              r=RK*(p**RN)
              IF(ABS(XRES).LT.TOLER) GOTO 10
          END DO
10        CONTINUE
      
      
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
          
   
      
      STATEV(109) = p
      STATEV(110) = r


      END IF
      

      DO K= 1,6      
          STATEV(K)=SI1(K)
          STATEV(K+6)=SI2(K)
          STATEV(K+12)=SI3(K)
          STATEV(K+18)=SI4(K)
          STATEV(K+24)=SI5(K)
          STATEV(K+30)=SI6(K)
          STATEV(K+36)=SI7(K)
          STATEV(K+42)=SI8(K)
          STATEV(K+48)=SI9(K)
          STATEV(K+54)=HJ1(K)
          STATEV(K+60)=HJ2(K)
          STATEV(K+66)=HJ3(K)
          STATEV(K+72)=HJ4(K)
          STATEV(K+78)=HJ5(K)
          STATEV(K+84)=HJ6(K)
          STATEV(K+90)=HJ7(K)
          STATEV(K+96)=HJ8(K)
          STATEV(K+102)=HJ9(K)
      END DO      
      
      
      
      
      
      
      
      
      
      
      STATEV(111) = XGT
      STATEV(112) = XKT
      STATEV(113) = GRM
      STATEV(114) = XKRM
      
      RETURN
      END
