!    EPIq v 1.2, Electron-phonon interaction over k and q points
!    Authors : Matteo Calandra, Gianni Profeta, Francesco Mauri, Giulio Volpato,
!    Nathalie Vast, Jelena Sjakste, Francesco Macheda, Giovanni Marini, Guglielmo Marchese

!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.

!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.

!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see <https://www.gnu.org/licenses/>.

PROGRAM generate

! Francesco Macheda, 28/12/2022, for bug reporting and suggestions write at macheda.franc@gmail.com         

!! SCOPE !!
! This code generates telescopic grids for a equilater triangle whose barycenter is at the center of the reference frame. We work in units of 2pi/a
! The algorithm is based on the method presented in Ref. [1] Phys. Rev. B 103, 134304, Appendix C
! The input is hardcoded and requires recompilation to be changed

!! INPUT !!
! inversion   : If .TRUE. inversion symmetry is used
! maxdepth    : Maximum depth of the telescopic grid; indicated as L in Ref. [1]
! mindepth    : Minimum depth of the telescopic grid; indicated as l in Ref. [1]
! N           : Prefactor for determination of the telescopic grid; indicated as N in Ref. [1]
! scalelength : Scale length of the interaction; indicated as p in Ref. [1]
! sidelength  : Length of one side of the starting triangle, centered around K or K'; equivalent to D*sqrt(3) in units of 2pi/a of Ref. [1]
! IWreduction : If .TRUE. the code uses symmetries to reduce the points to the Irriducible Wedge of the First Brillouin Zone


!! OUTPUT !!
! .dat files that contain teloscopic grid points and thei width

!! HARDCODED VARIABLES !!
! bg          : set of reciprocal lattice space vectors, units of 2pi/a
! Kpoint      : high-symmetry point K , for a chosen choice of bg, in units of 2pi/a
! Kprimepoint : high-symmetry point K', for a chosen choice of bg, in units of 2pi/a
! rotmatr     : it depends on the choice of bg and Kpoint

IMPLICIT NONE
!!!!! PRECISION OF REAL !!!!!
INTEGER, PARAMETER :: DP = 8
!! Double precision

!!!!! PI !!!!!
REAL(DP), PARAMETER :: Pi=3.141592653589793
!! Pi greco

!!!!! INPUT VARIABLES   !!!!!
LOGICAL, PARAMETER :: IWreduction = .TRUE.
!! If .TRUE. the code uses symmetries to reduce the points to the Irriducible Wedge of the First Brillouin Zone
LOGICAL, PARAMETER :: inversion = .FALSE.
!! If .TRUE. inversion symmetry is used
INTEGER, PARAMETER :: maxdepth = 5
!! Maximum depth of the telescopic grid
INTEGER, PARAMETER :: mindepth = 5
!! Minimum depth of the telescopic grid
INTEGER, PARAMETER :: N = 18
!! Prefactor for determination of the telescopic grid
REAL(DP), PARAMETER :: scalelength=3.0_DP
!! Scale length of the interaction
REAL(DP), PARAMETER :: sidelength=2.0_DP/3.0_DP*cos(Pi/6.0_DP)*2.0_DP
!! Length of one side of the starting triangle, centered around K or K'

!!!!! GENERAL VARIABLES !!!!!
INTEGER, PARAMETER :: nrot = 24
!! Number of rotations
REAL(DP), PARAMETER :: eps=1d-6
!! Tolerance
INTEGER, PARAMETER :: unit_write = 999
!! Unit to write
REAL(DP), PARAMETER :: theta=Pi/6.0_DP
!! Rotation angle 
REAL(DP) :: kpt(2,4**(maxdepth))
!! Grid points
REAL(DP), ALLOCATABLE :: kptBZ(:,:)
!! Grid points in Brillouin Zone (BZ)
REAL(DP), ALLOCATABLE :: kptWS(:,:)
!! Grid points in Wigner Seitz zone (WS)
REAL(DP), ALLOCATABLE :: kptIW(:,:)
!! Grid points in Irreducible Wedge zone (IW) of the BZ
REAL(DP) :: kpt_new(2,4**(maxdepth))
!! Grid points, auxiliary
REAL(DP) :: weigth(4**(maxdepth))
!! Grid weigth 
REAL(DP), ALLOCATABLE :: weigthBZ(:)
!! Grid weigth BZ
REAL(DP), ALLOCATABLE :: weigthWS(:)
!! Grid weigth WS
REAL(DP), ALLOCATABLE :: weigthIW(:)
!! Grid weigth IW
REAL(DP) :: triangles_list(2,3,4**(maxdepth))
!! All the triangles identified by their 2-dimensional 3 vertices
REAL(DP) :: triangles_list_new(2,3,4**(maxdepth))
!! All the triangles identified by their 2-dimensional 3 vertices, auxiiary
REAL(DP) :: Kpoint(2), Kprimepoint(2)
!! Coordinates of K and K' points
REAL(DP) :: kptKKprime(2,2*4**(maxdepth))
!! Grid points
REAL(DP) :: kptKKprime_3d(3,2*4**(maxdepth))
!! Grid points in 3d
REAL(DP) :: rotmatr(2,2)
!! Rotation matrix for the triangle of kpt
REAL(DP) :: bg(3,3)
!! Reciprocal lattice vectors

!!!!! WORK VARIABLES !!!!!
INTEGER :: tmp(4**(maxdepth))
!! tmp vector
REAL(DP) :: vertices(2,3)
!! Vertices of the triangle
REAL(DP) :: newvertices(2,3)
!! New vertices of the triangle
REAL(DP) :: triangles(2,3,4)
!! Vertices of the triangles
REAL(DP) :: pts_out(2,4)
!! New points of the grid
REAL(DP) :: central_pt(2)
!! Central point for a triangle 
INTEGER :: it
!! Current depth level
INTEGER :: ii
!! Local variable
INTEGER :: jj
!! Local variable
INTEGER :: counter_points
!! Number of points generated
REAL(DP) :: distance
!! Distance of the triangle from the origin
LOGICAL :: genkpt
!! If this is .true., the kpoints inside the triangles are generated

!!!!! wsinit VARIABLES !!!!!
INTEGER, PARAMETER :: nrwsx=200
INTEGER :: nrws
REAL(DP), ALLOCATABLE :: rws(:,:)

!!!!! INPUT CHECK !!!!!
IF (maxdepth < mindepth) THEN
  print*, 'Maxdept < Mindept'
  CALL EXIT()
ENDIF  
!
! Kpoint and Kprimepoint definitions
!
Kpoint=(/ 1.0_DP/3.0_DP, 1.0_DP/sqrt(3.0_DP) /)
Kprimepoint=(/ 2.0_DP/3.0_DP, 0.0_DP /)
!
! Initialize quantities
!
kpt                = 0.0_DP
kptKKprime         = 0.0_DP
weigth             = 0.0_DP
triangles_list     = 0.0_DP
triangles_list_new = 0.0_DP
!
! Initialize the origin (now we set K in 0 and disregard K' for the moment, basically one can rerun moving the origin to K' simply)
!
kpt(:,1)       = 0.0_DP
weigth(1)      = 1.0_DP
tmp(1)         = 1 
counter_points = 1
!
! Initialize the BZ vertices
!
vertices(1,1)         = -sidelength/2.0_DP
vertices(2,1)         = -sidelength/2.0_DP/sqrt(3.0_DP)
vertices(1,2)         = sidelength/2.0_DP
vertices(2,2)         = -sidelength/2.0_DP/sqrt(3.0_DP)
vertices(1,3)         = 0.0_DP
vertices(2,3)         = sidelength/sqrt(3.0_DP)
triangles_list(:,:,1) = vertices(:,:)
!
! I generate the list of triangles for the maximum depth, then I decide when to stop filling it with points as a function of the distance following Ref. [1]
! NB : This is NOT the best algorithm for memory reasons, but is the easiest to write. One should generate them on-the-fly.
!
genkpt=.true.
DO it = 1, maxdepth
  DO ii = 1, 4**(it -1)
    vertices(:,:) = triangles_list(:,:,ii)
    CALL centralpoint(vertices,central_pt)
    distance=0.0_DP
    distance=sqrt(dot_product(central_pt,central_pt))
    IF (it>mindepth) THEN
        genkpt=.false.
      IF (distance < sidelength/sqrt(3.0_DP)/N*4**((maxdepth-it)/scalelength)) THEN
        genkpt=.true. 
      ENDIF
    ENDIF
    CALL inner(vertices,newvertices,triangles,pts_out,genkpt)
    triangles_list_new(:,:,4*(ii-1)+1)=triangles(:,:,1)
    triangles_list_new(:,:,4*(ii-1)+2)=triangles(:,:,2)
    triangles_list_new(:,:,4*(ii-1)+3)=triangles(:,:,3)
    triangles_list_new(:,:,4*(ii-1)+4)=triangles(:,:,4)
    IF (genkpt) THEN
      kpt(:,counter_points+1)=pts_out(:,2)
      kpt(:,counter_points+2)=pts_out(:,3)
      kpt(:,counter_points+3)=pts_out(:,4)
      tmp(counter_points+1)= it
      tmp(counter_points+2)= it
      tmp(counter_points+3)= it
      counter_points=counter_points+3
      DO jj=1, counter_points
        IF(sqrt(dot_product(pts_out(:,1)-kpt(:,jj),pts_out(:,1)-kpt(:,jj))) < 1d-8) THEN
          tmp(jj) = it
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  triangles_list=triangles_list_new
ENDDO
!
! Now I need to generate the weights
!
DO ii = 1, counter_points
  weigth(ii)=1.0_DP/(4**(tmp(ii)))/2.0_DP !The 2.0 factor comes from the fact that we are only generating half of the BZ 
ENDDO
!
! Generate rotation matrix
!
rotmatr(1,1) =  cos(theta)
rotmatr(1,2) = -sin(theta)
rotmatr(2,1) =  sin(theta)
rotmatr(2,2) =  cos(theta)
!
! Bring the points around K and K'
!
DO ii=1,4**(maxdepth)
  kptKKprime(:,ii)=matmul(rotmatr(:,:),kpt(:,ii))+Kpoint(:)
  kptKKprime(1,4**(maxdepth)+ii)=kpt(1,ii)
  kptKKprime(2,4**(maxdepth)+ii)=-kpt(2,ii)
  kptKKprime(:,4**(maxdepth)+ii)=matmul(rotmatr(:,:),kptKKprime(:,4**(maxdepth)+ii))+Kprimepoint(:)
ENDDO
kptKKprime_3d(1,:) = kptKKprime(1,:)
kptKKprime_3d(2,:) = kptKKprime(2,:)
kptKKprime_3d(3,:) = 0.0_DP
!
! Generate grids of points of the correct length
! NB : Up to here everything is 2d, from now on it is 3d
!
ALLOCATE(kptBZ(3,2*counter_points))
ALLOCATE(weigthBZ(2*counter_points))
ALLOCATE(kptWS(3,2*counter_points))
ALLOCATE(weigthWS(2*counter_points))
DO ii=1,counter_points
  kptBZ(:,ii)=kptKKprime_3d(:,ii)
  kptBZ(:,counter_points+ii)=kptKKprime_3d(:,4**(maxdepth)+ii)
  weigthBZ(ii)=weigth(ii)
  weigthBZ(counter_points+ii)=weigth(ii)
ENDDO
!
! Write to file
!
OPEN(unit=unit_write,file='Points_BZ.dat')
DO ii=1,2*counter_points
  WRITE(unit_write,*) kptBZ(:,ii),weigthBZ(ii)
ENDDO
CLOSE(unit_write)
!
! Same grids, in the WS zone
!
bg(:,1) = (/ 1.000000, 0.577350, 0.000000 /)
bg(:,2) = (/ 0.000000, 1.154701, 0.000000 /)
bg(:,3) = (/ 0.000000, 0.000000, 1.000000 /)
ALLOCATE(rws(4,nrwsx))
rws=0.0_DP
CALL wsinit(rws, nrwsx, nrws, bg)
!
! Write to file
!
OPEN(unit=unit_write,file='Points_WS.dat')
DO ii=1, 2*counter_points
  call backtoWS(kptBZ(:,ii),kptWS(:,ii),rws,nrwsx,nrws,bg)
  weigthWS(ii)=weigthBZ(II)
  WRITE (unit_write,*) kptWS(:,ii), weigthWS(ii)
END DO
CLOSE(unit_write)
!
! If wanted, reduce the grid by symmetry
! NB : the reduction is perormed in a non optimal way, so it takes a lot of time. I know how to make it fast, but need a volounteer.
! 
IF (IWreduction) THEN
  !
  CALL reducetoIW(2*counter_points,kptWS,weigthWS,kptIW,weigthIW)
  !
  OPEN(unit=unit_write,file='Points_IW.dat')
  DO ii=1,size(kptIW,2)
    WRITE(unit_write,*) kptIW(:,ii), weigthIW(ii)
  ENDDO
  CLOSE(unit_write)
  ! 
  OPEN(unit=unit_write,file='Points_IW_with_number.dat')
  WRITE(unit_write,*) size(kptIW,2)
  DO ii=1,size(kptIW,2)
    WRITE(unit_write,*) kptIW(:,ii), weigthIW(ii)
  ENDDO
  CLOSE(unit_write)
  !
  print*, 'Number of unreduced points is: ', 2*counter_points
  !
  print*, 'Number of reduced points is: ', SIZE(kptIW,2)
  !
  print*, 'Check that the sum of weigths is 1: ', SUM(weigthIW)
  !
ENDIF
!
IF (.NOT. IWreduction)  print*, 'Number of unreduced points is: ', 2*counter_points
!
CONTAINS
  !  
  SUBROUTINE inner(vertices_in,vertices_out,triangles,pts_out,genkpt)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This routine takes a triangle, find the vertices of the inner triangle and generate the three points that are not the origin !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  IMPLICIT NONE
  REAL(DP), INTENT(IN) :: vertices_in(2,3)
  !! Input vertices of the outer triangle
  LOGICAL, INTENT(IN) :: genkpt
  !! If .true., I generate the points
  REAL(DP), INTENT(OUT) :: vertices_out(2,3)
  !! Input vertices of the inner triangle
  REAL(DP), INTENT(OUT) :: triangles(2,3,4)
  !! Vertices of the triangles as output
  REAL(DP), INTENT(OUT) :: pts_out(2,4)
  !! New points of the grid
  REAL(DP) :: num, den
  !! Local variables
  INTEGER :: currtriang
  !! Local variables
  !
  vertices_out(:,1) = (vertices_in(:,1)+vertices_in(:,2))/2.0_DP
  vertices_out(:,2) = (vertices_in(:,1)+vertices_in(:,3))/2.0_DP
  vertices_out(:,3) = (vertices_in(:,2)+vertices_in(:,3))/2.0_DP
  !
  triangles(:,1,1) = vertices_out(:,1)
  triangles(:,2,1) = vertices_out(:,2)
  triangles(:,3,1) = vertices_out(:,3)
  triangles(:,1,2) = vertices_out(:,1)
  triangles(:,2,2) = vertices_out(:,2)
  triangles(:,3,2) = vertices_in(:,1)
  triangles(:,1,3) = vertices_out(:,1)
  triangles(:,2,3) = vertices_out(:,3)
  triangles(:,3,3) = vertices_in(:,2)
  triangles(:,1,4) = vertices_out(:,2)
  triangles(:,2,4) = vertices_out(:,3)
  triangles(:,3,4) = vertices_in(:,3)
  !
  IF (genkpt) THEN
    !
    currtriang=1
    CALL centralpoint(triangles(:,:,currtriang),pts_out(:,currtriang))
    currtriang=2
    CALL centralpoint(triangles(:,:,currtriang),pts_out(:,currtriang))
    currtriang=3
    CALL centralpoint(triangles(:,:,currtriang),pts_out(:,currtriang))
    currtriang=4
    CALL centralpoint(triangles(:,:,currtriang),pts_out(:,currtriang))
    !
  ENDIF
  !
  END SUBROUTINE inner 
  !
  SUBROUTINE centralpoint(triangles,pts_out)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This routine takes a triangles and find its central point !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  IMPLICIT NONE
  REAL(DP), INTENT(IN) :: triangles(2,3)
  !! Input triangle
  REAL(DP), INTENT(OUT) :: pts_out(2)
  !! Output central point
  REAL(DP) :: num
  !! Numerator
  REAL(DP) :: den
  !! Denominator
  !
  num=0.0_DP
  num=num+ (triangles(1,1)**2+triangles(2,1)**2)*(triangles(2,2)-triangles(2,3))
  num=num+ (triangles(1,2)**2+triangles(2,2)**2)*(triangles(2,3)-triangles(2,1))
  num=num+ (triangles(1,3)**2+triangles(2,3)**2)*(triangles(2,1)-triangles(2,2))
  den=0.0_DP
  den=den+triangles(1,1)*(triangles(2,2)-triangles(2,3))
  den=den-triangles(2,1)*(triangles(1,2)-triangles(1,3))
  den=den+triangles(1,2)*triangles(2,3)
  den=den-triangles(1,3)*triangles(2,2)
  den=den*2
  pts_out(1) = num/den 
  num=0.0_DP
  num=num+ (triangles(1,1)**2+triangles(2,1)**2)*(triangles(1,3)-triangles(1,2))
  num=num+ (triangles(1,2)**2+triangles(2,2)**2)*(triangles(1,1)-triangles(1,3))
  num=num+ (triangles(1,3)**2+triangles(2,3)**2)*(triangles(1,2)-triangles(1,1))
  pts_out(2) = num/den
  !
  END SUBROUTINE centralpoint
  !
  SUBROUTINE reducetoIW(dimWS,WS,wWS,IW,wIW)
  !
  IMPLICIT NONE
  INTEGER, PARAMETER :: unit_write=123
  !! unit write
  INTEGER, INTENT(IN) :: dimWS
  !! Dimension of the grid of points
  REAL(DP), INTENT(IN) :: WS(3,dimWS)
  !! Grid in the WS 
  REAL(DP), INTENT(IN) :: wWS(dimWS)
  !! Weigth of the grid in the WS 
  REAL(DP), INTENT(INOUT), ALLOCATABLE :: IW(:,:)
  !! Grid in the IW
  REAL(DP), INTENT(INOUT), ALLOCATABLE :: wIW(:)
  !! Weigth of the grid in the IW
  REAL(DP), ALLOCATABLE :: IWtmp(:,:)
  !! Grid in the IW
  REAL(DP), ALLOCATABLE :: wIWtmp(:)
  !! Grid in the IW
  INTEGER :: counterIW
  !! Counter for the vectors in IW
  REAL(DP) :: O(3,3,nrot)
  !! Symmetry matrix per graphene, or per BN + time_reversal !TO CHECK
  INTEGER :: ikbz
  !! Loop over kpoint of the WS 
  INTEGER :: ikiw
  !! Loop over kpoint of the IW
  INTEGER :: irot
  !! Loop over rotations
  REAL(DP) :: kpttmp(3)
  !! Temporary kpoint
  LOGICAL :: found
  !! Logical for found
  INTEGER :: counterself
  !! hHeck index
  REAL(DP) :: distance, distance0
  !! Distance between points
  INTEGER, ALLOCATABLE :: already_found(:,:)
  !! Integer for check
  INTEGER :: sancheck
  !! Integer for sanity check
  !
  ALLOCATE(IWtmp(3,dimWS))
  ALLOCATE(wIWtmp(dimWS))
  O(1,:,1) =  (/  1.0000000,  0.0000000,  0.0000000 /)
  O(2,:,1) =  (/  0.0000000,  1.0000000,  0.0000000 /)
  O(3,:,1) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,2) =  (/ -1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,2) =  (/  0.0000000, -1.0000000,  0.0000000 /)
    O(3,:,2) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,2) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,2) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,2) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  O(1,:,3) =  (/ -1.0000000,  0.0000000,  0.0000000 /)
  O(2,:,3) =  (/  0.0000000,  1.0000000,  0.0000000 /)
  O(3,:,3) =  (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,4) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,4) =  (/  0.0000000, -1.0000000,  0.0000000 /)
    O(3,:,4) =  (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,4) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,4) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,4) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,5) =  (/  0.5000000, -0.8660254,  0.0000000 /)
    O(2,:,5) =  (/  0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,5) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,5) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,5) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,5) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,6) =  (/  0.5000000,  0.8660254,  0.0000000 /)
    O(2,:,6) =  (/ -0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,6) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,6) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,6) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,6) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  O(1,:,7) =  (/ -0.5000000, -0.8660254,  0.0000000 /)
  O(2,:,7) =  (/  0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,7) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  O(1,:,8) =  (/ -0.5000000,  0.8660254,  0.0000000 /)
  O(2,:,8) =  (/ -0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,8) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  O(1,:,9) =  (/  0.5000000, -0.8660254,  0.0000000 /)
  O(2,:,9) =  (/ -0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,9) =  (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  O(1,:,10) = (/  0.5000000,  0.8660254,  0.0000000 /)
  O(2,:,10) = (/  0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,10) = (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,11) = (/ -0.5000000, -0.8660254,  0.0000000 /)
    O(2,:,11) = (/ -0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,11) = (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,11) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,11) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,11) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,12) = (/ -0.5000000,  0.8660254,  0.0000000 /)
    O(2,:,12) = (/  0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,12) = (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,12) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,12) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,12) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,13) = (/ -1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,13) = (/  0.0000000, -1.0000000,  0.0000000 /)
    O(3,:,13) = (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,13) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,13) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,13) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  O(1,:,14) = (/  1.0000000,  0.0000000,  0.0000000 /)
  O(2,:,14) = (/  0.0000000,  1.0000000,  0.0000000 /)
  O(3,:,14) = (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,15) = (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,15) = (/  0.0000000, -1.0000000,  0.0000000 /)
    O(3,:,15) = (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,15) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,15) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,15) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  O(1,:,16) = (/ -1.0000000,  0.0000000,  0.0000000 /)
  O(2,:,16) = (/  0.0000000,  1.0000000,  0.0000000 /)
  O(3,:,16) = (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  O(1,:,17) = (/ -0.5000000,  0.8660254,  0.0000000 /)
  O(2,:,17) = (/ -0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,17) = (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  O(1,:,18) = (/ -0.5000000, -0.8660254,  0.0000000 /)
  O(2,:,18) = (/  0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,18) = (/  0.0000000,  0.0000000, -1.0000000 /)
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,19) = (/  0.5000000,  0.8660254,  0.0000000 /)
    O(2,:,19) = (/ -0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,19) = (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,19) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,19) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,19) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,20) = (/  0.5000000, -0.8660254,  0.0000000 /)
    O(2,:,20) = (/  0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,20) = (/  0.0000000,  0.0000000, -1.0000000 /)
  ELSE
    O(1,:,20) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,20) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,20) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,21) = (/ -0.5000000,  0.8660254,  0.0000000 /)
    O(2,:,21) = (/  0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,21) = (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,21) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,21) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,21) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  IF (inversion .EQV. .TRUE.) THEN
    O(1,:,22) = (/ -0.5000000, -0.8660254,  0.0000000 /)
    O(2,:,22) = (/ -0.8660254,  0.5000000,  0.0000000 /)
    O(3,:,22) = (/  0.0000000,  0.0000000,  1.0000000 /)
  ELSE
    O(1,:,22) =  (/  1.0000000,  0.0000000,  0.0000000 /)
    O(2,:,22) =  (/  0.0000000,  1.0000000,  0.0000000 /)
    O(3,:,22) =  (/  0.0000000,  0.0000000,  1.0000000 /)
  ENDIF
  !
  O(1,:,23) = (/  0.5000000,  0.8660254,  0.0000000 /)
  O(2,:,23) = (/  0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,23) = (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  O(1,:,24) = (/  0.5000000, -0.8660254,  0.0000000 /)
  O(2,:,24) = (/ -0.8660254, -0.5000000,  0.0000000 /)
  O(3,:,24) = (/  0.0000000,  0.0000000,  1.0000000 /)
  !
  IWtmp(:,1) = WS(:,1)
  wIWtmp(:)  = 0.0_DP
  wIWtmp(1)  = wWS(1)
  counterIW=1
  !
  ! First I find the IW points...
  !
  DO ikbz=2,dimWS
    print*, ikbz,'/',dimWS
    found=.false.
    DO ikiw=1,counterIW
      alpha: DO irot=2,nrot
        kpttmp(:)=matmul(O(:,:,irot),IWtmp(:,ikiw))
        distance=sqrt(dot_product(kpttmp(:)-IWtmp(:,ikiw),kpttmp(:)-IWtmp(:,ikiw)))
        IF (distance .lt. eps) THEN
          CYCLE alpha
        ENDIF
        distance=sqrt(dot_product(kpttmp(:)-WS(:,ikbz),kpttmp(:)-WS(:,ikbz)))
        IF (distance .lt. eps) THEN
          found=.true.
          EXIT alpha
        ENDIF
      ENDDO alpha
    ENDDO
    IF (.NOT. found) THEN
      counterIW=counterIW+1
      IWtmp(:,counterIW) = WS(:,ikbz)
      wIWtmp(counterIW)  = wWS(ikbz)
    ENDIF
  ENDDO
  !
  ! ...then I find the correct weigths
  !
  ALLOCATE(already_found(counterIW,dimWS))
  already_found=0
  DO ikiw=1,counterIW
    print*, ikiw, '/',counterIW
    DO irot=1,nrot
      DO ikbz=1,dimWS
        kpttmp(:)=matmul(O(:,:,irot),IWtmp(:,ikiw))
        distance=sqrt(dot_product(kpttmp(:)-IWtmp(:,ikiw),kpttmp(:)-IWtmp(:,ikiw)))
        IF (distance .lt. eps) THEN
          CYCLE
        ENDIF
        distance=sqrt(dot_product(kpttmp(:)-WS(:,ikbz),kpttmp(:)-WS(:,ikbz)))
        IF (distance .lt. eps) THEN
          IF (already_found(ikiw,ikbz)==0) THEN
            already_found(ikiw,ikbz)=1
            wIWtmp(ikiw)  = wIWtmp(ikiw)+wWS(ikbz) 
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  !
  ! Sanity check. Explanation :: I put already_found = 1 for all the cases when an IW vector generates a WS vector, EXCEPT for when the IW vector and the WS vectors coincide. I put it now to 1.
  !
  DO ikiw=1,counterIW
    print*, ikiw, '/',counterIW
    DO ikbz=1,dimWS
      distance=sqrt(dot_product(WS(:,ikbz)-IWtmp(:,ikiw),WS(:,ikbz)-IWtmp(:,ikiw))) 
      IF (distance .lt. eps) THEN
        already_found(ikiw,ikbz)=1       
      ENDIF
    ENDDO
  ENDDO
  !
  ! Now, each ikbz should have been found (one or more times, but in any case at least once) EXCLUSIVELY by one IW vector. If I fix already_found on the WS index (ikbz) then I should have only 1 element which is non zero. This is the check.
  !
  DO ikbz=1,dimWS
    print*, ikbz, '/',dimWS
    sancheck=0
    sancheck=SUM(already_found(:,ikbz)) 
    IF (sancheck/=1) THEN
      print*, ikbz,sancheck
      print*, 'Sanity check failed, crushing'
      CALL EXIT
    ENDIF
  ENDDO
  !
  ! End sanity check
  !
  ! Second sanity check
  !
  OPEN(unit=unit_write,file='Points_WS_from_IW.dat')
  DO ikiw=1,counterIW
    print*, ikiw, '/',counterIW
    WRITE(unit_write,*) IWtmp(:,ikiw)
    delta: DO irot=2,nrot
      kpttmp(:)=matmul(O(:,:,irot),IWtmp(:,ikiw))
      distance=sqrt(dot_product(kpttmp(:)-IWtmp(:,ikiw),kpttmp(:)-IWtmp(:,ikiw)))
      IF (distance .lt. eps) THEN
        CYCLE delta
      ELSE
        WRITE(unit_write,*) kpttmp(:)
      ENDIF
    ENDDO delta
  ENDDO
  CLOSE(unit_write)
  !
  ! End second sanity check
  !
  ALLOCATE(IW(3,counterIW))
  ALLOCATE(wIW(counterIW))
  !
  DO ikiw=1,counterIW
    IW(:,ikiw) = IWtmp(:,ikiw)
    wIW(ikiw)  = wIWtmp(ikiw)
  ENDDO
  !
  END SUBROUTINE reducetoIW
  ! -----------------------------------------------------------------------------------------
  SUBROUTINE backtoWS(v, ws, rws, nrwsx, nrws, bg)
  ! -----------------------------------------------------------------------------------------
  !! 03/2019 - F. Macheda
  !! This subroutines takes a vector "v" like a k-point and bring it back to the 
  !! first Wigner-Seitz cell. 
  ! -----------------------------------------------------------------------------------------
  ! 
  IMPLICIT NONE
  ! 
  REAL(kind=DP), INTENT(IN) :: v(3) 
  !! Input vector
  INTEGER, INTENT(IN) :: nrws
  !! Number of WS vectors
  INTEGER, INTENT(IN) :: nrwsx
  !! Maximum number of WS vector 
  REAL(kind=DP),INTENT(IN) :: rws(4,nrwsx)
  !! List of WS vectors
  REAL(kind=DP), INTENT(OUT) :: ws(3)
  !! Vector back into the first WS cell. 
  REAL(DP), INTENT(IN) :: bg(3,3)
  !! Reciprocal lattice vectors
  REAL(DP), PARAMETER :: eps8=1d-8
  !! Tolerance
  ! 
  ! Local variables
  INTEGER :: L, M, N
  !! l,m,n directions 
  INTEGER :: i
  !! Index on number of WS vector
  INTEGER :: minpos
  !! Minimum position
  INTEGER, PARAMETER :: nn = 3, nz=0 
  !! number of neighbours
  ! 
  REAL(kind=DP) :: minvalore
  !! Minimal value
  REAL(kind=DP) :: dist
  !! Distance
  REAL(kind=DP) :: distances(nrws)
  ! 
  ws(:) = 0.0_DP
  distances(:) = 0.0_DP 
  ! 
  alpha : DO L=-nn, nn
    DO M=-nn, nn
      DO N=-nz, nz
        ws(:)=v(:)+L*bg(:,1)+M*bg(:,2)+N*bg(:,3)
        DO i=1, nrws
          distances(i) = SQRT( (ws(1)-rws(2,i))**2 + (ws(2)-rws(3,i))**2 + (ws(3)-rws(4,i))**2 )
        ENDDO
        minpos = find_minimum(distances, nrws)
        dist = SQRT( ws(1)**2 + ws(2)**2 + ws(3)**2 )
        IF (dist < distances(minpos) + eps8) exit alpha
      END DO ! N
    END DO ! M
  ENDDO alpha ! L
  ! 
  ! -----------------------------------------------------------------------------------------
  END SUBROUTINE backtoWS
  ! -----------------------------------------------------------------------------------------
  !-----------------------------------------------------------------------
  PURE FUNCTION find_minimum(grid, grid_dim) RESULT(minpos)
  !-----------------------------------------------------------------------
  !!
  !! Return the position of a minimum and its value in a grid
  !! 
  ! 
  INTEGER, INTENT(in) :: grid_dim
  !! Grid dimension
  REAL(kind=DP), INTENT(in) :: grid(grid_dim)
  !! Actual grid
  !
  ! Local variable
  INTEGER :: i 
  !! Index of the grid
  REAL(kind=DP) :: minvalore
  !! Minimum value
  INTEGER :: minpos
  !! Return the minimum position
  !  
  minvalore = grid(1)
  minpos = 1
  DO i=2, grid_dim
    IF (grid(i) < minvalore) THEN !supposing only one minimum
      minpos = i
      minvalore = grid(i)
    ENDIF
  ENDDO  
  !-----------------------------------------------------------------------
  END FUNCTION find_minimum
  !-----------------------------------------------------------------------
  subroutine wsinit(rws,nrwsx,nrws,atw)        
  !!
  !! Find neighbours
  !! 
  implicit none
  integer i, ii, ir, jr, kr, nrws, nrwsx, nx, nz
  real(DP) eps, rws(0:3,nrwsx), atw(3,3)
  parameter (eps=1.0d-6,nx=2,nz=0)
  ii = 1
  do ir=-nx,nx
     do jr=-nx,nx
        do kr=-nz,nz
           do i=1,3
                   rws(i,ii) = atw(i,1)*ir + atw(i,2)*jr + atw(i,3)*kr
           end do
           rws(0,ii)=rws(1,ii)*rws(1,ii)+rws(2,ii)*rws(2,ii)+&
           & rws(3,ii)*rws(3,ii)
           rws(0,ii)=0.5d0*rws(0,ii)
           if (rws(0,ii).gt.eps) ii = ii + 1
           if (ii.gt.nrwsx) print*, 'errore'
        end do
     end do
  end do
  nrws = ii - 1
  return
  end subroutine wsinit
  !-----------------------------------------------------------------------
END PROGRAM generate
