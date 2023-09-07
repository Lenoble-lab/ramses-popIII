!================================================================
!================================================================
!================================================================
!================================================================
subroutine condinit(x,u,dx,nn)
  use amr_parameters
  use hydro_commons
  use poisson_parameters
  use const
  use constants, only: mH, kB, factG_in_cgs
  use rt_parameters, only : iIons,nIons

  use krome_user                            ! Krome user module
  use krome_getphys

  implicit none
  integer ::nn                            ! Number of cells
  real(dp)::dx                            ! Cell size
  real(dp),dimension(1:nvector,1:nvar)::u ! Conservative variables
  real(dp),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !================================================================
  ! This routine generates initial conditions for RAMSES.
  ! Positions are in user units:
  ! x(i,1:3) are in [0,boxlen]**ndim.
  ! U is the conservative variable vector. Conventions are here:
  ! U(i,1): d, U(i,2:ndim+1): d.u,d.v,d.w and U(i,ndim+2): E.
  ! Q is the primitive variable vector. Conventions are here:
  ! Q(i,1): d, Q(i,2:ndim+1):u,v,w and Q(i,ndim+2): P.
  ! If nvar >= ndim+3, remaining variables are treated as passive
  ! scalars in the hydro solver.
  ! U(:,:) and Q(:,:) are in user units.
  !================================================================
    integer :: i,j,id,iu,iv,iw,ip
  real(dp):: x0,y0,z0,rc,rs,xx,yy,zz,pi,r0,d0,B0,p0,omega0
  integer :: ivar, np
  real(dp),dimension(1:nvector,1:nvar+3),save::q   ! Primitive variables
  real(dp) :: beta_dense_core,alpha_dense_core,crit,delta_rho
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  id=1; iu=2; iv=3; iw=4; ip=5
  x0=0.5*boxlen
  y0=0.5*boxlen
  z0=0.5*boxlen
  pi=acos(-1.0d0)

  ! cloud radius equal to unity
  r0 = 1.0
  ! cloud density equal to unity
  d0 = 1.0
  ! cloud rotation, beta is the ratio E_cin/E_g
  beta_dense_core=0.1 ! 0.1
  omega0 = sqrt(beta_dense_core*4.*pi)

  ! cloud pressure to ensure initial temperature to 200 K
  p0 = alpha_dense_core*d0*8.*pi/15.
  p0 = 200/scale_T2 * d0
  ! vertical magnetic field
  ! B0 = sqrt(4.*pi/5.)/0.53*crit

  DO i=1,nn
     xx=x(i,1)-x0
     yy=x(i,2)-y0
     zz=x(i,3)-z0
     rc=sqrt(xx**2+yy**2)
     rs=sqrt(xx**2+yy**2+zz**2)

     !Bx component
     !q(i,6     ) = 0.
     !q(i,nvar+1) = 0.

     !By component
     !q(i,7     ) = 0.
     !q(i,nvar+2) = 0.

     !Bz component
     !q(i,8     ) = B0
     !q(i,nvar+3) = B0

     IF(rs .le. r0) THEN 
       !q(i,id) = d0*(1.0+delta_rho*cos(2.*atan(yy/xx)))!(2.0*(xx/rc)**2-1.0))
      !  q(i,id) = d0*r0**2/(r0**2+rs**2)
       q(i,id) = d0
       q(i,iu) = omega0 * yy
       q(i,iv) = -omega0 * xx
       q(i,iw) = 0.0
      !  q(i,ip) = alpha_dense_core*q(i,id)*8.*pi/15.
       q(i,ip) = p0
     ELSE
       q(i,id) = d0/1000.
       xx = r0 * xx / rc
       yy = r0 * yy / rc
       q(i,iu) = 0 ! omega0 * yy
       q(i,iv) = 0 ! omega0 * xx
       q(i,iw) = 0.0
       q(i,ip) = p0/1000.
     ENDIF
ENDDO

  ! Convert primitive to conservative variables
  ! density -> density
  u(1:nn,1)=q(1:nn,1)
  ! velocity -> momentum
  u(1:nn,2)=q(1:nn,1)*q(1:nn,2)
#if NDIM>1
  u(1:nn,3)=q(1:nn,1)*q(1:nn,3)
#endif
#if NDIM>2
  u(1:nn,4)=q(1:nn,1)*q(1:nn,4)
#endif
  ! kinetic energy
  u(1:nn,ndim+2)=0.0d0
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5d0*q(1:nn,1)*q(1:nn,2)**2
#if NDIM>1
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5d0*q(1:nn,1)*q(1:nn,3)**2
#endif
#if NDIM>2
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+0.5d0*q(1:nn,1)*q(1:nn,4)**2
#endif
  ! thermal pressure -> total fluid energy
  u(1:nn,ndim+2)=u(1:nn,ndim+2)+q(1:nn,ndim+2)/(gamma-1.0d0)
#if NENER>0
  ! radiative pressure -> radiative energy
  ! radiative energy -> total fluid energy
  do ivar=1,nener
    u(1:nn,ndim+2+ivar)=q(1:nn,ndim+2+ivar)/(gamma_rad(ivar)-1.0d0)
    u(1:nn,ndim+2)=u(1:nn,ndim+2)+u(1:nn,ndim+2+ivar)
  enddo
#endif

  if(krome_chem)then
    q(1:nn,iIons+nIons+1)  = 2.014d-09  !E
    q(1:nn,iIons+nIons+2)  = 2.184d-13  !H-
    q(1:nn,iIons+nIons+3)  = 7.469d-01  !H
    q(1:nn,iIons+nIons+4)  = 0.24375  !HE
    q(1:nn,iIons+nIons+5)  = 5.570d-03  !H2
    q(1:nn,iIons+nIons+6)  = 6.306d-05  !D
    q(1:nn,iIons+nIons+7)  = 1.041d-05  !HD
    q(1:nn,iIons+nIons+8)  = 3.711d-06  !H+
    q(1:nn,iIons+nIons+9)  = 0.12d-05 !HE+ same ratio as H/H+
    q(1:nn,iIons+nIons+10)  = 2.770d-15  !H2+
    q(1:nn,iIons+nIons+11)  = 2.629d-10  !D+
    q(1:nn,iIons+nIons+12)  = 1.613d-16  !HE++

    ! q(1:nn,iIons+nIons+1)  = get_electrons(q(1,iIons+nIons+1:iIons+nIons+12)) ! set neutral medium
    ! if (id == 1) print*, "E density : ", q(1:nn,iIons+nIons+1)
  endif

#if NVAR>NDIM+2+NENER
  !KROME: passive scalars, these include only the chemical species.
  ! the gas temperature is not included.
  do ivar=ndim+3+nener, nvar
    u(1:nn,ivar)=q(1:nn,1)*q(1:nn,ivar)
  end do
#endif

end subroutine condinit

