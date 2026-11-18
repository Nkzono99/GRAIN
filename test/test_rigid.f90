! SPDX-License-Identifier: MPL-2.0
program test_rigid
  use grain_kinds, only: dp
  use grain_rigid, only: rotation_matrix,rigid_omega,rigid_drift
  use grain_particles, only: particles_t,initialize_particles
  use grain_domain, only: domain_t
  use grain_contacts, only: contacts_t,rebuild_contacts
  use test_support, only: check,close_to
  implicit none
  type(particles_t) :: p
  type(domain_t) :: domain
  type(contacts_t) :: c
  real(dp) :: q(4),l(3),inertia(3),omega(3),r(3,3),initial,energy,zero(3,2),x(3,2)
  integer :: step
  character(len=:), allocatable :: error
  q=[1.0_dp,0.0_dp,0.0_dp,0.0_dp]
  l=[0.3_dp,0.7_dp,1.0_dp]
  inertia=[1.0_dp,1.5_dp,2.0_dp]
  initial=0.5_dp*sum(l*l/inertia)
  do step=1,10000
    call rigid_drift(q,l,inertia,1e-3_dp)
  end do
  omega=rigid_omega(q,l,inertia)
  r=rotation_matrix(q)
  energy=0.5_dp*dot_product(l,omega)
  call close_to(sum(q*q),1.0_dp,1e-14_dp,'rigid unit quaternion')
  call check(abs(energy-initial)/initial<1e-6_dp,'free asymmetric body energy is conserved to midpoint error')
  call check(maxval(abs(matmul(r,inertia*matmul(transpose(r),omega))-l))<1e-14_dp, &
    'world angular momentum is conserved')
  call check(norm2(omega-l/inertia)>0.01_dp,'asymmetric body precesses')
  ! Overlapping proxy spheres in one body generate no internal repulsion.
  zero=0; x=0; x(1,2)=0.5_dp
  call initialize_particles(p,1.0_dp,1.0_dp,x,zero,zero)
  allocate(p%owner(2),source=1)
  call rebuild_contacts(p,domain,c,error)
  call check(.not. allocated(error),'clump contact construction')
  call check(c%n==0,'same-body member collision is excluded')
  p%owner=[1,2]
  call rebuild_contacts(p,domain,c,error)
  call check(.not. allocated(error),'distinct-body contact construction')
  call check(c%n==1,'different bodies retain contact')
  print '(a)', 'PASS: asymmetric rigid-body precession and internal contact exclusion'
end program
