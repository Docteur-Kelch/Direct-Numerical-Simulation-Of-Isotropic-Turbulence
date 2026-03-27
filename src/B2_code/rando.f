

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
subroutine randini
!
!  randini is used to initialize the random number generators.  iseed is a
!  positive INTEGER :: less than 1.0e9.  The basic random number generator is
!  taken from Press et al., Numerical Recipes, p. 199 and is based on
!  Knuth's suggestion for a portable random number generator.  mseed is
!  any large number less than m=1.0e9.
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
INTEGER ::  m,mseed,i,ii,inext,inextp,iseed,k,irptr,inorm
INTEGER :: nrand,mj,mk
REAL :: rm
parameter (m=1000000000,mseed=161803398,rm=1.0/m)

!       The dimension 55 is special and should not be modified; see Knuth.

INTEGER :: ma(55)
REAL :: randar(500),xnorm
common /randnos/ randar,irptr,nrand,ma,inext,inextp
common /randnor/ xnorm,inorm
save /randnos/,/randnor/
!
nrand=157
!!
!        write(*,*) 'Enter random number seed < 1.0e9'
!        read(*,*) iseed
iseed=217
!!
iseed=mod(iseed,m)

!       Initialize ma(55).

mj=mseed-iseed
mj=mod(mj,m)
if (mj.lt.0) mj=mj+m
ma(55)=mj
mk=1

!       Now initialize the rest of the table, in a slightly random order,
!       with numbers that are not especially random.

do 10 i=1,54
ii=mod(21*i,55)
ma(ii)=mk
mk=mj-mk
if (mk.lt.0) mk=mk+m
mj=ma(ii)
10     continue

!       Randomize them by "warming up the generator."

do 30 k=1,4
do 20 i=1,55
ma(i)=ma(i)-ma(1+mod(i+30,55))
if (ma(i).lt.0) ma(i)=ma(i)+m
20        continue
30     continue
inext=0
inextp=31

!       Exercise generator before storing in shuffling table.

do 40 i=1,nrand
inext=inext+1
if (inext.eq.56) inext=1
inextp=inextp+1
if (inextp.eq.56) inextp=1
mj=ma(inext)-ma(inextp)
if (mj.lt.0) mj=mj+m
ma(inext)=mj
40     continue

!       Now fill shuffling table.

do 50 i=1,nrand
inext=inext+1
if (inext.eq.56) inext=1
inextp=inextp+1
if (inextp.eq.56) inextp=1
mj=ma(inext)-ma(inextp)
if (mj.lt.0) mj=mj+m
ma(inext)=mj
randar(i)=mj*rm
50     continue
inext=inext+1
if (inext.eq.56) inext=1
inextp=inextp+1
if (inextp.eq.56) inextp=1
mj=ma(inext)-ma(inextp)
if (mj.lt.0) mj=mj+m
ma(inext)=mj
irptr=int(mj*rm*nrand)+1
xnorm=0.0
inorm=0
return
end
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
subroutine randa(x)
!
!  randa generates uniform random numbers in the interval [0,1).
!  It must be initialized with a call to randini.
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
INTEGER ::  m,mseed,inext,inextp,irptr
INTEGER :: nrand,mj
REAL :: rm
parameter (m=1000000000,mseed=161803398,rm=1.0/m)

!       The dimension 55 is special and should not be modified; see Knuth.

INTEGER :: ma(55)
REAL :: randar(500),x
common /randnos/ randar,irptr,nrand,ma,inext,inextp
save /randnos/
!
!       Extract random number from shuffling table.

x=randar(irptr)
irptr=int(nrand*x)+1

!       Generate a new random number.

inext=inext+1
if (inext.eq.56) inext=1
inextp=inextp+1
if (inextp.eq.56) inextp=1
mj=ma(inext)-ma(inextp)
if (mj.lt.0) mj=mj+m
ma(inext)=mj
randar(irptr)=mj*rm
return
end
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
subroutine randg(x)
!
!  randg generates standard normal deviates.  It uses randa, which must be
!  initialized by a call to randini.
!
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
INTEGER ::  inorm
REAL :: twopi

parameter(twopi=6.28318531)
REAL :: x,xr,xnorm
common /randnor/ xnorm,inorm
save /randnor/
!
if (inorm.eq.1) then
x=xnorm
inorm=0
else
10        call randa(x)
!          -------------
if (x.le.0.0) go to 10
xr=sqrt(-2.0*log(x))
CALL randa(x)
!          -------------
xnorm=xr*sin(twopi*x)
x=xr*cos(twopi*x)
inorm=1
end if
return
end
