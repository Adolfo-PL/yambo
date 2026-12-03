!
! License-Identifier: GPL
!
! Copyright (C) 2026 Adolfo Partida
!
! Authors: Adolfo Partida, with AI assistance (Claude Code)
!
! Casida response with a frequency-dependent kernel fxc(G,G';z), one frequency at
! a time. Only BLAS/LAPACK is used, so tests/chi_dynamic builds this file alone.
! The routines are recursive: K_Chi_dynamic calls them from OpenMP threads.
!
! Conventions are those of K_kernel/K_stored_in_a_big_matrix/K_diago_*:
!
!  * H0 is Yambo's BS_mat without the fxc part: transition energies plus the
!    static kernel (exchange). N x N in TDA, 2N x 2N with coupling, where the
!    coupling blocks carry the factor i of K_kernel ("C" block times cI).
!  * The fxc part of a block is  Kf_xy = c diag(s) V_x^H fxc(z) V_y diag(s),
!    with V_res the excitation vertices (O_tddft_R in mode "R"), V_cpl the
!    de-excitation ones (mode "C"), s = sqrt(f) and c = Co/(4 pi) of K_kernel.
!    For a Hermitian static fxc this is exactly what K_kernel adds to BS_mat.
!  * a = d sqrt(f) and b = conj(d) sqrt(f) are the resonant residual vectors of
!    K_diago_left/right_residuals. The anti-resonant ones are (i b, i a).
!
! Returned is  resp = B^T [z - M(z)]^-1 A  with
!
!    coupling: M = H0 + [[ Kf_rr, i Kf_rc ], [ i Kf_cr, -Kf_cc ]],  A=(a,i b), B=(b,i a)
!    TDA     : the two diagonal blocks alone, the anti-resonant one being
!              -conj(H0) - Kf_cc (A = -R* of K_stored_in_a_big_matrix).
!
! Resp_ii = -Co_factor*resp is what K_diago_response_functions accumulates as
! -Co_factor*sum_l R_L R_R/(z-E_l) (TDA: plus the anti-resonant mirror). With a
! z-independent Hermitian fxc the two agree identically.
!
! Every block uses the same retarded fxc(z), z = w + i eta, as the pair-space
! Dyson equation chi = [chi0^-1 - K(z)]^-1 requires: the anti-resonant pairs see
! fxc at +w through their own vertices, not a mirror of the resonant block.
!
module TDDFT_Chi_dynamic_m
 use pars, only: SP,DP
 implicit none
 private
 public :: TDDFT_Chi_dynamic_kernel,TDDFT_Chi_dynamic_response
 public :: TDDFT_Chi_pair_response,TDDFT_Chi_pair_bubble,TDDFT_Chi_kernel_from_response
 public :: TDDFT_Chi_full_response,TDDFT_Chi_full_bubble,TDDFT_Chi_full_dynamic_response
 public :: TDDFT_Chi_spectral_setup,TDDFT_Chi_spectral_response
 public :: TDDFT_Chi_mdr_response,TDDFT_Chi_kernel_mdr
 public :: TDDFT_Chi_exchange_free_split,TDDFT_Chi_first_order_kernel
 public :: TDDFT_Chi_static_nq_kernel,TDDFT_Chi_static_nq_contract,TDDFT_Chi_perG_inverse
 public :: TDDFT_Chi_elementwise_inverse
 complex(DP), parameter :: zero=(0._DP,0._DP),one=(1._DP,0._DP),ci=(0._DP,1._DP)
contains
 !
 recursive subroutine TDDFT_Chi_dynamic_kernel(fxc,v_left,v_right,s,c,kernel,ierr)
   ! kernel(t,t') = c s_t [ sum_GG' conj(v_left(G,t)) fxc(G,G') v_right(G',t') ] s_t'
   complex(DP), intent(in)  :: fxc(:,:),v_left(:,:),v_right(:,:)
   real(DP),    intent(in)  :: s(:),c
   complex(DP), intent(out) :: kernel(:,:)
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: fv(:,:)
   integer :: ng,nt,it
   ! ierr: 1 fxc not square, 2 vertex G size, 3 vertex/s/kernel transition size
   ierr=1
   ng=size(fxc,1)
   if (ng<1.or.size(fxc,2)/=ng) return
   ierr=2
   if (size(v_left,1)/=ng.or.size(v_right,1)/=ng) return
   ierr=3
   nt=size(v_right,2)
   if (nt<1.or.size(v_left,2)/=nt.or.size(s)/=nt) return
   if (size(kernel,1)/=nt.or.size(kernel,2)/=nt) return
   allocate(fv(ng,nt))
   call zgemm('N','N',ng,nt,ng,one,fxc,ng,v_right,ng,zero,fv,ng)
   call zgemm('C','N',nt,nt,ng,cmplx(c,0._DP,kind=DP),v_left,ng,fv,ng,zero,kernel,nt)
   deallocate(fv)
   do it=1,nt
     kernel(:,it)=kernel(:,it)*s(it)
     kernel(it,:)=kernel(it,:)*s(it)
   enddo
   ierr=0
 end subroutine TDDFT_Chi_dynamic_kernel
 !
 recursive subroutine TDDFT_Chi_dynamic_response(z,H0,fxc,v_res,v_cpl,s,c,a,b,coupling,resp,ierr)
   complex(DP), intent(in)  :: z,H0(:,:),fxc(:,:),v_res(:,:),v_cpl(:,:),a(:),b(:)
   real(DP),    intent(in)  :: s(:),c
   logical,     intent(in)  :: coupling
   complex(DP), intent(out) :: resp
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: M(:,:),K(:,:),rhs(:)
   integer,     allocatable :: ipiv(:)
   integer :: n,nh,i,info
   ! ierr: 10+ kernel size error, 20 H0 size, 30+info singular z-M (LAPACK info>0), 40 LAPACK argument
   resp=zero
   n=size(a)
   nh=n
   if (coupling) nh=2*n
   ierr=20
   if (size(b)/=n.or.size(H0,1)/=nh.or.size(H0,2)/=nh) return
   allocate(K(n,n),M(nh,nh),rhs(nh),ipiv(nh))
   if (coupling) then
     M=-H0
     call TDDFT_Chi_dynamic_kernel(fxc,v_res,v_res,s,c,K,ierr)
     if (ierr/=0) goto 1
     M(:n,:n)=M(:n,:n)-K
     call TDDFT_Chi_dynamic_kernel(fxc,v_res,v_cpl,s,c,K,ierr)
     if (ierr/=0) goto 1
     M(:n,n+1:)=M(:n,n+1:)-ci*K
     call TDDFT_Chi_dynamic_kernel(fxc,v_cpl,v_res,s,c,K,ierr)
     if (ierr/=0) goto 1
     M(n+1:,:n)=M(n+1:,:n)-ci*K
     call TDDFT_Chi_dynamic_kernel(fxc,v_cpl,v_cpl,s,c,K,ierr)
     if (ierr/=0) goto 1
     M(n+1:,n+1:)=M(n+1:,n+1:)+K
     do i=1,nh
       M(i,i)=M(i,i)+z
     enddo
     rhs(:n)=a
     rhs(n+1:)=ci*b
     call solve(nh,M,rhs,ierr)
     if (ierr/=0) goto 1
     resp=sum(b*rhs(:n))+sum(ci*a*rhs(n+1:))
   else
     ! Resonant block: b^T (z - H0 - Kf_rr)^-1 a
     call TDDFT_Chi_dynamic_kernel(fxc,v_res,v_res,s,c,K,ierr)
     if (ierr/=0) goto 1
     M=-H0-K
     do i=1,n
       M(i,i)=M(i,i)+z
     enddo
     rhs=a
     call solve(n,M,rhs,ierr)
     if (ierr/=0) goto 1
     resp=sum(b*rhs)
     ! Anti-resonant block: (i a)^T (z + conj(H0) + Kf_cc)^-1 (i b)
     call TDDFT_Chi_dynamic_kernel(fxc,v_cpl,v_cpl,s,c,K,ierr)
     if (ierr/=0) goto 1
     M=conjg(H0)+K
     do i=1,n
       M(i,i)=M(i,i)+z
     enddo
     rhs=b
     call solve(n,M,rhs,ierr)
     if (ierr/=0) goto 1
     resp=resp-sum(a*rhs)
   endif
   ierr=0
1  if (ierr>0.and.ierr<10) ierr=10+ierr
   deallocate(K,M,rhs,ipiv)
 contains
   subroutine solve(m_dim,mat,x,err)
     integer,     intent(in)    :: m_dim
     complex(DP), intent(inout) :: mat(:,:),x(:)
     integer,     intent(out)   :: err
     call zgesv(m_dim,1,mat,m_dim,ipiv,x,m_dim,info)
     err=0
     if (info>0) err=30
     if (info<0) err=40
   end subroutine solve
 end subroutine TDDFT_Chi_dynamic_response
 !
 ! Export side (BSEChiOut). The G-resolved coupled response of a BSE matrix M,
 !
 !   chi(G,G') = c B_G^T [z - M]^-1 A_G',  B_G = s (V_r(G,:), i V_c(G,:)),
 !                                          A_G'= s (conj V_r(G',:), i conj V_c(G',:)),
 !
 ! is the head formula of TDDFT_Chi_dynamic_response for every pair of G. With
 ! M = diag(E,-E) it is the bubble of TDDFT_Chi_pair_bubble.
 !
 recursive subroutine TDDFT_Chi_pair_response(z,M,v_res,v_cpl,s,c,chi,ierr)
   complex(DP), intent(in)  :: z,M(:,:),v_res(:,:),v_cpl(:,:)
   real(DP),    intent(in)  :: s(:),c
   complex(DP), intent(out) :: chi(:,:)
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: W(:,:),X(:,:),B(:,:)
   integer,     allocatable :: ipiv(:)
   integer :: n,nh,ng,ig,i,info
   ! ierr: 20 sizes, 30 singular z-M, 40 LAPACK argument
   chi=zero
   n=size(s); nh=2*n; ng=size(v_res,1)
   ierr=20
   if (size(M,1)/=nh.or.size(M,2)/=nh.or.size(v_res,2)/=n.or.any(shape(v_cpl)/=(/ng,n/))) return
   if (size(chi,1)/=ng.or.size(chi,2)/=ng) return
   allocate(W(nh,nh),X(nh,ng),B(ng,nh),ipiv(nh))
   do ig=1,ng
     X(:n,ig)=s*conjg(v_res(ig,:))
     X(n+1:,ig)=ci*s*conjg(v_cpl(ig,:))
     B(ig,:n)=s*v_res(ig,:)
     B(ig,n+1:)=ci*s*v_cpl(ig,:)
   enddo
   W=-M
   do i=1,nh
     W(i,i)=W(i,i)+z
   enddo
   call zgesv(nh,ng,W,nh,ipiv,X,nh,info)
   ierr=0
   if (info>0) ierr=30
   if (info<0) ierr=40
   if (ierr==0) call zgemm('N','N',ng,ng,nh,cmplx(c,0._DP,kind=DP),B,ng,X,nh,zero,chi,ng)
   deallocate(W,X,B,ipiv)
 end subroutine TDDFT_Chi_pair_response
 !
 recursive subroutine TDDFT_Chi_pair_bubble(z,E,v_res,v_cpl,s,c,chi)
   ! chi(G,G') = c sum_t s_t^2 [ V_r V_r^H/(z-E_t) - V_c V_c^H/(z+E_t) ](G,G')
   complex(DP), intent(in)  :: z,v_res(:,:),v_cpl(:,:)
   real(DP),    intent(in)  :: E(:),s(:),c
   complex(DP), intent(out) :: chi(:,:)
   complex(DP), allocatable :: Y(:,:)
   integer :: n,ng,t
   n=size(s); ng=size(v_res,1)
   allocate(Y(ng,n))
   do t=1,n
     Y(:,t)=v_res(:,t)*s(t)**2/(z-E(t))
   enddo
   call zgemm('N','C',ng,ng,n,cmplx(c,0._DP,kind=DP),Y,ng,v_res,ng,zero,chi,ng)
   do t=1,n
     Y(:,t)=v_cpl(:,t)*s(t)**2/(z+E(t))
   enddo
   call zgemm('N','C',ng,ng,n,cmplx(-c,0._DP,kind=DP),Y,ng,v_cpl,ng,one,chi,ng)
   deallocate(Y)
 end subroutine TDDFT_Chi_pair_bubble
 !
 ! Coupling in the whole transition space. Every row A of the coupled BSE matrix (2N
 ! resonant and anti-resonant transitions) has its own vertex v(:,A), occupation factor
 ! f_A (negative for the anti-resonant ones), s_A = sqrt(f_A) (i sqrt|f_A| then, as the
 ! sqrt_f of K_kernel), energy E_A and oscillator d_A: BSS_eh_f, BSS_eh_E and
 ! BSS_dipoles_opt over BS_H_dim. Anti-resonant blocks derived from the resonant ones
 ! (q=0) are the case v = (v_res, v_cpl), s = (s, i s), E = (E, -E), d = (d, conj d),
 ! where these routines reduce to the pair ones above; explicit anti-resonant
 ! transitions (finite q) need them.
 !
 recursive subroutine TDDFT_Chi_full_response(z,M,v,s,c,chi,ierr)
   ! chi(G,G') = c sum_AB s_A v(G,A) [z - M]^-1_AB s_B conj(v(G',B))
   complex(DP), intent(in)  :: z,M(:,:),v(:,:),s(:)
   real(DP),    intent(in)  :: c
   complex(DP), intent(out) :: chi(:,:)
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: W(:,:),X(:,:),B(:,:)
   integer,     allocatable :: ipiv(:)
   integer :: nh,ng,ig,i,info
   ! ierr: 20 sizes, 30 singular z-M, 40 LAPACK argument
   chi=zero
   nh=size(s); ng=size(v,1)
   ierr=20
   if (size(M,1)/=nh.or.size(M,2)/=nh.or.size(v,2)/=nh) return
   if (size(chi,1)/=ng.or.size(chi,2)/=ng) return
   allocate(W(nh,nh),X(nh,ng),B(ng,nh),ipiv(nh))
   do ig=1,ng
     X(:,ig)=s*conjg(v(ig,:))
     B(ig,:)=s*v(ig,:)
   enddo
   W=-M
   do i=1,nh
     W(i,i)=W(i,i)+z
   enddo
   call zgesv(nh,ng,W,nh,ipiv,X,nh,info)
   ierr=0
   if (info>0) ierr=30
   if (info<0) ierr=40
   if (ierr==0) call zgemm('N','N',ng,ng,nh,cmplx(c,0._DP,kind=DP),B,ng,X,nh,zero,chi,ng)
   deallocate(W,X,B,ipiv)
 end subroutine TDDFT_Chi_full_response
 !
 recursive subroutine TDDFT_Chi_full_bubble(z,E,v,s,c,chi)
   ! chi(G,G') = c sum_A s_A^2 v(G,A) conj(v(G',A))/(z-E_A)
   complex(DP), intent(in)  :: z,v(:,:),s(:)
   real(DP),    intent(in)  :: E(:),c
   complex(DP), intent(out) :: chi(:,:)
   complex(DP), allocatable :: Y(:,:)
   integer :: nh,ng,i
   nh=size(s); ng=size(v,1)
   allocate(Y(ng,nh))
   do i=1,nh
     Y(:,i)=v(:,i)*s(i)**2/(z-E(i))
   enddo
   call zgemm('N','C',ng,ng,nh,cmplx(c,0._DP,kind=DP),Y,ng,v,ng,zero,chi,ng)
   deallocate(Y)
 end subroutine TDDFT_Chi_full_bubble
 !
 ! BSEChiSolver= "diago": the chi of TDDFT_Chi_full_response from one diagonalization of M
 ! (right eigenvectors R, LAPACK zgeev), M = R diag(E) R^-1, so that
 !
 !   [z - M]^-1 = R diag(1/(z - E_l)) R^-1
 !   chi(G,G') = c sum_l Pv(G,l) Qv(l,G')/(z - E_l),  Pv = B R,  Qv = R^-1 X,
 !   B(G,A) = s_A v(G,A),  X(A,G') = s_A conj(v(G',A))   (B and X of TDDFT_Chi_full_response)
 !
 ! Pv and Qv are built once (TDDFT_Chi_spectral_setup); each frequency is then a sum over the
 ! eigenvalues (TDDFT_Chi_spectral_response), with no linear solve. Valid for any
 ! diagonalizable M (complex E_l allowed); rcond_R, the reciprocal condition number of R
 ! (columns of unit norm), is small when M is close to defective. For real E_l grouped in
 ! +-E pairs this is the sum over excitons of the BSE response.
 !
 recursive subroutine TDDFT_Chi_spectral_setup(M,v,s,E,Pv,Qv,rcond_R,ierr)
   complex(DP), intent(in)  :: M(:,:),v(:,:),s(:)
   complex(DP), intent(out) :: E(:),Pv(:,:),Qv(:,:)
   real(DP),    intent(out) :: rcond_R
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: A(:,:),R(:,:),B(:,:),wk(:),cwk(:)
   real(DP),    allocatable :: rwk(:)
   integer,     allocatable :: ipiv(:)
   complex(DP) :: vl(1,1),wq(1)
   real(DP)    :: anorm
   integer     :: nh,ng,ig,info,lw
   ! ierr: 20 sizes, 30 singular eigenvector matrix, 40 LAPACK argument, 41 zgeev not converged
   E=zero; Pv=zero; Qv=zero; rcond_R=0._DP
   nh=size(s); ng=size(v,1)
   ierr=20
   if (size(M,1)/=nh.or.size(M,2)/=nh.or.size(v,2)/=nh.or.size(E)/=nh) return
   if (any(shape(Pv)/=(/ng,nh/)).or.any(shape(Qv)/=(/nh,ng/))) return
   allocate(A(nh,nh),R(nh,nh),B(ng,nh),rwk(2*nh),cwk(2*nh),ipiv(nh))
   A=M
   call zgeev('N','V',nh,A,nh,E,vl,1,R,nh,wq,-1,rwk,info)
   lw=max(1,int(real(wq(1))))
   allocate(wk(lw))
   call zgeev('N','V',nh,A,nh,E,vl,1,R,nh,wk,lw,rwk,info)
   deallocate(wk)
   if (info<0) then; ierr=40; goto 1; endif
   if (info>0) then; ierr=41; goto 1; endif
   do ig=1,ng
     B(ig,:)=s*v(ig,:)
     Qv(:,ig)=s*conjg(v(ig,:))
   enddo
   call zgemm('N','N',ng,nh,nh,one,B,ng,R,nh,zero,Pv,ng)
   ! Qv = R^-1 X from the LU factors of R (no explicit inverse)
   anorm=maxval(sum(abs(R),dim=1))
   call zgetrf(nh,nh,R,nh,ipiv,info)
   if (info<0) then; ierr=40; goto 1; endif
   if (info>0) then; ierr=30; goto 1; endif
   call zgecon('1',nh,R,nh,anorm,rcond_R,cwk,rwk,info)
   call zgetrs('N',nh,ng,R,nh,ipiv,Qv,nh,info)
   if (info/=0) then; ierr=40; goto 1; endif
   ierr=0
1  if (ierr/=0) then
     Pv=zero; Qv=zero
   endif
   deallocate(A,R,B,rwk,cwk,ipiv)
 end subroutine TDDFT_Chi_spectral_setup
 !
 recursive subroutine TDDFT_Chi_spectral_response(z,E,Pv,Qv,c,chi,ierr)
   ! chi(G,G') = c sum_l Pv(G,l) Qv(l,G')/(z - E_l)
   complex(DP), intent(in)  :: z,E(:),Pv(:,:),Qv(:,:)
   real(DP),    intent(in)  :: c
   complex(DP), intent(out) :: chi(:,:)
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: Y(:,:)
   integer :: nh,ng,l
   ! ierr: 20 sizes, 30 z on an eigenvalue (z - M singular)
   chi=zero
   nh=size(E); ng=size(Pv,1)
   ierr=20
   if (size(Pv,2)/=nh.or.any(shape(Qv)/=(/nh,ng/)).or.any(shape(chi)/=(/ng,ng/))) return
   ierr=30
   if (minval(abs(z-E))<=tiny(1._DP)) return
   allocate(Y(ng,nh))
   do l=1,nh
     Y(:,l)=Pv(:,l)/(z-E(l))
   enddo
   call zgemm('N','N',ng,ng,nh,cmplx(c,0._DP,kind=DP),Y,ng,Qv,nh,zero,chi,ng)
   deallocate(Y)
   ierr=0
 end subroutine TDDFT_Chi_spectral_response
 !
 recursive subroutine TDDFT_Chi_full_dynamic_response(z,H0,fxc,v,s,c,d,resp,ierr)
   ! resp = sum_AB s_A conj(d_A) [z - H0 - Kf(z)]^-1_AB s_B d_B,
   ! Kf(A,B) = c s_A s_B sum_GG' conj(v(G,A)) fxc(G,G') v(G',B)
   complex(DP), intent(in)  :: z,H0(:,:),fxc(:,:),v(:,:),s(:),d(:)
   real(DP),    intent(in)  :: c
   complex(DP), intent(out) :: resp
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: M(:,:),fv(:,:),rhs(:)
   integer,     allocatable :: ipiv(:)
   integer :: nh,ng,i,info
   ! ierr: 11 fxc not square, 12 vertex G size, 20 H0/vertex/d size, 30 singular, 40 LAPACK argument
   resp=zero
   nh=size(s); ng=size(fxc,1)
   ierr=11
   if (ng<1.or.size(fxc,2)/=ng) return
   ierr=12
   if (size(v,1)/=ng) return
   ierr=20
   if (size(v,2)/=nh.or.size(d)/=nh.or.size(H0,1)/=nh.or.size(H0,2)/=nh) return
   allocate(M(nh,nh),fv(ng,nh),rhs(nh),ipiv(nh))
   call zgemm('N','N',ng,nh,ng,one,fxc,ng,v,ng,zero,fv,ng)
   call zgemm('C','N',nh,nh,ng,cmplx(c,0._DP,kind=DP),v,ng,fv,ng,zero,M,nh)
   do i=1,nh
     M(:,i)=-M(:,i)*s(i)
     M(i,:)=M(i,:)*s(i)
   enddo
   M=M-H0
   do i=1,nh
     M(i,i)=M(i,i)+z
   enddo
   rhs=s*d
   call zgesv(nh,1,M,nh,ipiv,rhs,nh,info)
   ierr=0
   if (info>0) ierr=30
   if (info<0) ierr=40
   if (ierr==0) resp=sum(s*conjg(d)*rhs)
   deallocate(M,fv,rhs,ipiv)
 end subroutine TDDFT_Chi_full_dynamic_response
 !
 ! Marini-Del Sole-Rubio kernel (PRL 91, 256402 (2003)). The exchange-free BSE matrix
 ! M_W = Ed + K_off is split into its diagonal Ed (the e-h attraction of each transition
 ! moved into its energy) and the off-diagonal coupling K_off, taken to first order:
 !
 !   [z - M_W]^-1 ~ g + g K_off g,  g = diag(1/(z - Ed))
 !
 !   p0(G,G') = c sum_A   s_A v(G,A) g_A conj(v(G',A)) s_A          (shifted bubble)
 !   dP1(G,G') = c sum_AB  s_A v(G,A) g_A K_off(A,B) g_B conj(v(G',B)) s_B
 !
 ! The kernel on the shifted bubble is p0^-1 dP1 p0^-1 (first order in dP1); on the
 ! reference bubble chi0 the diagonal shift adds chi0^-1 - p0^-1:
 !
 !   fxc = chi0^-1 - P^-1,  P^-1 = p0^-1 - p0^-1 dP1 p0^-1
 !
 ! Exact when K_off = 0. Same vertices, s and c as TDDFT_Chi_full_response. The paper moves
 ! one shift per q, Delta_q = W_KK, into P0; here Ed holds each transition's own W_tt, and
 ! the chi0^-1 - p0^-1 term carries the shift (doc/greens_function_fxc.md, Literature checks).
 !
 ! Nanoquanta-type kernel (BSEChiOut= "nq"; Sottile, Olevano, Reining, PRL 91, 056402 (2003),
 ! Eq. 3, resonant part, and Adragna, Del Sole, Marini, PRB 68, 165108 (2003), Eqs. 9 and 11,
 ! with anti-resonant and coupling terms; see doc/greens_function_fxc.md): the same
 ! routines with the diagonal of W not moved into the energies, Ed = E and Koff = M_W - diag(E)
 ! (the whole W part). Then g = diag(1/(z-E)), p0 is the reference bubble chi0, and
 !
 !   dP1(G,G') = c sum_AB s_A v(G,A) W_AB s_B conj(v(G',B)) / ((E_A - z)(E_B - z)) = T2(z)
 !
 ! (W_AB the W part of the BSE matrix, sign included). TDDFT_Chi_kernel_mdr(chi0,chi0,T2)
 ! returns fxc = chi0^-1 T2 chi0^-1: with the same matrix in both slots chi0^-1 - p0^-1 vanishes.
 !
 recursive subroutine TDDFT_Chi_mdr_response(z,Ed,Koff,v,s,c,p0,dP1)
   complex(DP), intent(in)  :: z,Ed(:),Koff(:,:),v(:,:),s(:)
   real(DP),    intent(in)  :: c
   complex(DP), intent(out) :: p0(:,:),dP1(:,:)
   complex(DP), allocatable :: Y(:,:),X(:,:),YK(:,:)
   integer :: nh,ng,i
   nh=size(s); ng=size(v,1)
   allocate(Y(ng,nh),X(ng,nh),YK(ng,nh))
   ! Y(G,A) = s_A v(G,A) g_A,  X(G',A) = s_A conj(v(G',A))  (s_A, not conj(s_A): i for
   ! the anti-resonant rows, as in TDDFT_Chi_full_response)
   do i=1,nh
     Y(:,i)=s(i)*v(:,i)/(z-Ed(i))
     X(:,i)=s(i)*conjg(v(:,i))
   enddo
   call zgemm('N','T',ng,ng,nh,cmplx(c,0._DP,kind=DP),Y,ng,X,ng,zero,p0,ng)
   ! dP1 = c (Y K_off) (g X)^T
   call zgemm('N','N',ng,nh,nh,one,Y,ng,Koff,nh,zero,YK,ng)
   do i=1,nh
     X(:,i)=X(:,i)/(z-Ed(i))
   enddo
   call zgemm('N','T',ng,ng,nh,cmplx(c,0._DP,kind=DP),YK,ng,X,ng,zero,dP1,ng)
   deallocate(Y,X,YK)
 end subroutine TDDFT_Chi_mdr_response
 !
 recursive subroutine TDDFT_Chi_kernel_mdr(chi0,p0,dP1,d,fxc,P,rcond,ierr,rcond_P)
   ! fxc = chi0^-1 - p0^-1 + p0^-1 dP1 p0^-1 and P = (p0^-1 - p0^-1 dP1 p0^-1)^-1, inverted on
   ! the Coulomb-symmetrized matrices D x D as TDDFT_Chi_kernel_from_response.
   ! rcond = reciprocal condition numbers of chi0~ and p0~; rcond_P (optional) that of P~^-1
   complex(DP), intent(in)  :: chi0(:,:),p0(:,:),dP1(:,:),d(:)
   complex(DP), intent(out) :: fxc(:,:),P(:,:)
   real(DP),    intent(out) :: rcond(2)
   integer,     intent(out) :: ierr
   real(DP),    intent(out), optional :: rcond_P
   complex(DP), allocatable :: A(:,:),B(:,:),C(:,:),T(:,:)
   real(DP) :: rcP
   integer :: ng,i,j
   ! ierr: 20 sizes, 31/32 singular chi0/p0, 33 singular P^-1
   ng=size(d)
   fxc=zero; P=zero; rcond=0._DP
   if (present(rcond_P)) rcond_P=0._DP
   ierr=20
   if (any(shape(chi0)/=(/ng,ng/)).or.any(shape(p0)/=(/ng,ng/)).or.any(shape(dP1)/=(/ng,ng/)).or.&
&      any(shape(fxc)/=(/ng,ng/)).or.any(shape(P)/=(/ng,ng/))) return
   allocate(A(ng,ng),B(ng,ng),C(ng,ng),T(ng,ng))
   do j=1,ng
     do i=1,ng
       A(i,j)=d(i)*chi0(i,j)*d(j)
       B(i,j)=d(i)*p0(i,j)*d(j)
       C(i,j)=d(i)*dP1(i,j)*d(j)
     enddo
   enddo
   call invert(A,rcond(1),ierr)
   if (ierr/=0) then; ierr=31; goto 1; endif
   call invert(B,rcond(2),ierr)
   if (ierr/=0) then; ierr=32; goto 1; endif
   ! B <- p0~^-1 - p0~^-1 dP1~ p0~^-1
   call zgemm('N','N',ng,ng,ng,one,C,ng,B,ng,zero,T,ng)
   call zgemm('N','N',ng,ng,ng,one,B,ng,T,ng,zero,C,ng)
   B=B-C
   do j=1,ng
     do i=1,ng
       fxc(i,j)=d(i)*(A(i,j)-B(i,j))*d(j)
     enddo
   enddo
   call invert(B,rcP,ierr)
   if (ierr/=0) then; ierr=33; goto 1; endif
   do j=1,ng
     do i=1,ng
       P(i,j)=B(i,j)/(d(i)*d(j))
     enddo
   enddo
   ierr=0
1  if (present(rcond_P)) then
     rcond_P=0._DP
     if (ierr==0) rcond_P=rcP
   endif
   deallocate(A,B,C,T)
 contains
   recursive subroutine invert(Mx,rc,err)
     complex(DP), intent(inout) :: Mx(:,:)
     real(DP),    intent(out)   :: rc
     integer,     intent(out)   :: err
     integer :: ipv(size(Mx,1)),info,m,lw
     complex(DP) :: wq(1)
     complex(DP), allocatable :: wk(:)
     real(DP) :: anorm,rwk(2*size(Mx,1))
     complex(DP) :: cwk(2*size(Mx,1))
     m=size(Mx,1)
     anorm=maxval(sum(abs(Mx),dim=1))
     err=1
     call zgetrf(m,m,Mx,m,ipv,info)
     if (info/=0) return
     call zgecon('1',m,Mx,m,anorm,rc,cwk,rwk,info)
     call zgetri(m,Mx,m,ipv,wq,-1,info)
     lw=max(1,int(real(wq(1))))
     allocate(wk(lw))
     call zgetri(m,Mx,m,ipv,wk,lw,info)
     deallocate(wk)
     if (info==0) err=0
   end subroutine invert
 end subroutine TDDFT_Chi_kernel_mdr
 !
 ! BSEChiOut= "mdr"/"nq" from the coupled BSE matrix M (K_Chi_export). The exchange
 !   X(A,B) = c s_A s_B sum_G conj(v(G,A)) d_G^2 v(G,B)
 ! acts on the G with xg(G) true (the kernel G set, without G=0 unless Lkind full). The
 ! exchange-free matrix M_W = M - X has the W part M_W - diag(E), whose diagonal is Wd.
 !   "mdr": Ed = diag(M_W) = E + Wd,  Koff = M_W - diag(Ed)  (the off-diagonal W)
 !   "nq" : Ed = E,                   Koff = M_W - diag(E)   (the whole W part)
 ! In both modes M_W = Koff + diag(Ed).
 !
 recursive subroutine TDDFT_Chi_exchange_free_split(mode,M,v,s,d,xg,c,E,Koff,Ed,Wd,ierr)
   character(*), intent(in)  :: mode
   complex(DP),  intent(in)  :: M(:,:),v(:,:),s(:),d(:)
   logical,      intent(in)  :: xg(:)
   real(DP),     intent(in)  :: c,E(:)
   complex(DP),  intent(out) :: Koff(:,:),Ed(:),Wd(:)
   integer,      intent(out) :: ierr
   complex(DP), allocatable :: U(:,:),Y(:,:)
   integer :: nh,ng,nx,i,ig
   ! ierr: 1 unknown mode, 20 sizes
   ierr=1
   if (trim(mode)/='mdr'.and.trim(mode)/='nq') return
   nh=size(s); ng=size(v,1)
   ierr=20
   if (any(shape(M)/=(/nh,nh/)).or.any(shape(Koff)/=(/nh,nh/)).or.size(v,2)/=nh.or.size(d)/=ng.or.&
&      size(xg)/=ng.or.size(E)/=nh.or.size(Ed)/=nh.or.size(Wd)/=nh) return
   nx=count(xg)
   allocate(U(max(nx,1),nh),Y(max(nx,1),nh))
   ! X = c U^T Y with U(G,A) = d_G^2 s_A conj(v(G,A)), Y(G,B) = s_B v(G,B)
   nx=0
   do ig=1,ng
     if (.not.xg(ig)) cycle
     nx=nx+1
     U(nx,:)=s*conjg(v(ig,:))*d(ig)**2
     Y(nx,:)=s*v(ig,:)
   enddo
   Koff=zero
   if (nx>0) call zgemm('T','N',nh,nh,nx,cmplx(c,0._DP,kind=DP),U,nx,Y,nx,zero,Koff,nh)
   Koff=M-Koff
   do i=1,nh
     Wd(i)=Koff(i,i)-E(i)
     if (trim(mode)=='mdr') then
       Ed(i)=Koff(i,i)
       Koff(i,i)=zero
     else
       Ed(i)=cmplx(E(i),0._DP,kind=DP)
       Koff(i,i)=Wd(i)
     endif
   enddo
   deallocate(U,Y)
   ierr=0
 end subroutine TDDFT_Chi_exchange_free_split
 !
 ! The kernel of TDDFT_Chi_exchange_free_split's (Ed, Koff) at one frequency, on the G subset
 ! idx (all G, or the in-plane ones with BSEGinplane); chi0 and d are already on idx.
 !   "mdr": fxc = chi0^-1 - p0^-1 + p0^-1 dP1 p0^-1
 !   "nq" : fxc = chi0^-1 T2 chi0^-1, chi0 in both slots of TDDFT_Chi_kernel_mdr (dP1 = T2)
 !
 recursive subroutine TDDFT_Chi_first_order_kernel(mode,z,Ed,Koff,v,s,c,idx,chi0,d,fxc,P,rcond,ierr,rcond_P)
   character(*), intent(in)  :: mode
   complex(DP),  intent(in)  :: z,Ed(:),Koff(:,:),v(:,:),s(:),chi0(:,:),d(:)
   integer,      intent(in)  :: idx(:)
   real(DP),     intent(in)  :: c
   complex(DP),  intent(out) :: fxc(:,:),P(:,:)
   real(DP),     intent(out) :: rcond(2)
   integer,      intent(out) :: ierr
   real(DP),     intent(out), optional :: rcond_P
   complex(DP), allocatable :: p0(:,:),dP1(:,:)
   real(DP) :: rcP
   integer :: ng
   ! ierr: 1 unknown mode, 20 sizes, else those of TDDFT_Chi_kernel_mdr
   fxc=zero; P=zero; rcond=0._DP; rcP=0._DP
   if (present(rcond_P)) rcond_P=0._DP
   ierr=1
   if (trim(mode)/='mdr'.and.trim(mode)/='nq') return
   ng=size(v,1)
   ierr=20
   if (any(idx<1).or.any(idx>ng).or.size(d)/=size(idx)) return
   allocate(p0(ng,ng),dP1(ng,ng))
   call TDDFT_Chi_mdr_response(z,Ed,Koff,v,s,c,p0,dP1)
   if (trim(mode)=='nq') then
     call TDDFT_Chi_kernel_mdr(chi0,chi0,dP1(idx,idx),d,fxc,P,rcond,ierr,rcP)
   else
     call TDDFT_Chi_kernel_mdr(chi0,p0(idx,idx),dP1(idx,idx),d,fxc,P,rcond,ierr,rcP)
   endif
   if (present(rcond_P)) rcond_P=rcP
   deallocate(p0,dP1)
 end subroutine TDDFT_Chi_first_order_kernel
 !
 ! BSEChiOut= "nqs"/"nqs-res": the static Nanoquanta kernel with the inverse of the pair
 ! functions taken in (transition, G) (doc/greens_function_fxc.md, "Static Nanoquanta kernel").
 ! A kernel enters the pair-space matrix as (TDDFT_Chi_full_dynamic_response, K_kernel)
 !   Kf(A,B) = c s_A s_B sum_GG' conj(v(G,A)) fxc(G,G') v(G',B),   i.e.  Kf = c S v^H fxc v S.
 ! fxc is chosen so that Kf is Kw, the W part of the BSE matrix ("nq" split, Koff):
 !   fxc = (1/c) (v+)^H H v+,   H = S^-1 Kw S^-1,   v+ = pseudo-inverse of v (SVD)
 ! Then Kf = S P H P S with P = v+ v. With rank(v) = nh (needs ng >= nh) P = 1 and Kf = Kw
 ! exactly: the Casida matrix of this kernel is the BSE matrix and its spectrum is the BSE one.
 ! With rank(v) < nh, Kf is the projection of the W part on the transitions the G basis
 ! represents, and resid = ||Kf - Kw||/||Kw|| measures what is lost. Singular values below
 ! tol times the largest are dropped (rank). No transition energy enters: the kernel is static
 ! and the same for QP and KS energies.
 !
 recursive subroutine TDDFT_Chi_static_nq_kernel(Kw,v,s,c,tol,fxc,rank,sv,resid,ierr)
   complex(DP), intent(in)  :: Kw(:,:),v(:,:),s(:)
   real(DP),    intent(in)  :: c,tol
   complex(DP), intent(out) :: fxc(:,:)
   integer,     intent(out) :: rank,ierr
   real(DP),    intent(out) :: sv(2),resid
   complex(DP), allocatable :: A(:,:),U(:,:),VT(:,:),work(:),vp(:,:)
   real(DP),    allocatable :: sig(:),rwork(:)
   integer :: nh,ng,mn,i,info,lwork
   ! ierr: 20 sizes, 21 zero occupation factor, 22 zero vertices, 40 LAPACK
   ! sv: largest singular value of v, smallest kept over largest
   fxc=zero; rank=0; sv=0._DP; resid=1._DP
   nh=size(s); ng=size(v,1)
   ierr=20
   if (nh<1.or.ng<1.or.any(shape(Kw)/=(/nh,nh/)).or.size(v,2)/=nh.or.&
&      any(shape(fxc)/=(/ng,ng/)).or.c<=0._DP.or.tol<0._DP) return
   ierr=21
   if (any(abs(s)<=tiny(1._DP))) return
   mn=min(ng,nh)
   allocate(A(ng,nh),U(ng,mn),VT(mn,nh),sig(mn),rwork(5*mn),work(1))
   A=v
   call zgesvd('S','S',ng,nh,A,ng,sig,U,ng,VT,mn,work,-1,rwork,info)
   lwork=max(1,int(real(work(1))))
   deallocate(work)
   allocate(work(lwork))
   A=v
   call zgesvd('S','S',ng,nh,A,ng,sig,U,ng,VT,mn,work,lwork,rwork,info)
   ierr=40
   if (info/=0) return
   ierr=22
   if (.not.sig(1)>0._DP) return
   rank=count(sig>tol*sig(1))
   sv(1)=sig(1)
   sv(2)=sig(rank)/sig(1)
   ! v+ = VT^H diag(1/sig) U^H over the kept singular values (nh x ng)
   allocate(vp(nh,ng))
   do i=1,rank
     U(:,i)=U(:,i)/sig(i)
   enddo
   call zgemm('C','C',nh,ng,rank,one,VT,mn,U,ng,zero,vp,nh)
   call TDDFT_Chi_static_nq_contract(Kw,v,vp,s,c,fxc,resid,ierr)
   deallocate(A,U,VT,sig,rwork,work,vp)
 end subroutine TDDFT_Chi_static_nq_kernel
 !
 ! The second half of the static Nanoquanta kernel, for any "inverse" vp (nh x ng) of the pair
 ! functions v (ng x nh): the SVD pseudo-inverse ("nqs", above) or the per-G inverse ("nqsg",
 ! TDDFT_Chi_perG_inverse). With H = S^-1 Kw S^-1
 !   fxc = (1/c) vp^H H vp,   Kf = c S v^H fxc v S = S P^H H P S,   P = vp v,
 ! so Kf = Kw exactly when P = 1, and resid = ||Kf - Kw||/||Kw|| measures the rest.
 ! ierr: 20 sizes, 21 zero occupation factor
 !
 recursive subroutine TDDFT_Chi_static_nq_contract(Kw,v,vp,s,c,fxc,resid,ierr)
   complex(DP), intent(in)  :: Kw(:,:),v(:,:),vp(:,:),s(:)
   real(DP),    intent(in)  :: c
   complex(DP), intent(out) :: fxc(:,:)
   real(DP),    intent(out) :: resid
   integer,     intent(out) :: ierr
   complex(DP), allocatable :: H(:,:),T(:,:),Kf(:,:)
   real(DP) :: nrm
   integer  :: nh,ng,i,j
   fxc=zero; resid=1._DP
   nh=size(s); ng=size(v,1)
   ierr=20
   if (nh<1.or.ng<1.or.any(shape(Kw)/=(/nh,nh/)).or.size(v,2)/=nh.or.any(shape(vp)/=(/nh,ng/)).or.&
&      any(shape(fxc)/=(/ng,ng/)).or.c<=0._DP) return
   ierr=21
   if (any(abs(s)<=tiny(1._DP))) return
   allocate(H(nh,nh),T(nh,ng),Kf(nh,nh))
   do j=1,nh
     do i=1,nh
       H(i,j)=Kw(i,j)/(s(i)*s(j))
     enddo
   enddo
   call zgemm('N','N',nh,ng,nh,one,H,nh,vp,nh,zero,T,nh)
   call zgemm('C','N',ng,ng,nh,cmplx(1._DP/c,0._DP,kind=DP),vp,nh,T,nh,zero,fxc,ng)
   ! the matrix this kernel puts in the Casida equation, against the W part
   deallocate(T)
   allocate(T(ng,nh))
   call zgemm('N','N',ng,nh,ng,one,fxc,ng,v,ng,zero,T,ng)
   call zgemm('C','N',nh,nh,ng,cmplx(c,0._DP,kind=DP),v,ng,T,ng,zero,Kf,nh)
   do j=1,nh
     do i=1,nh
       Kf(i,j)=s(i)*Kf(i,j)*s(j)
     enddo
   enddo
   nrm=sqrt(sum(abs(Kw)**2))
   resid=sqrt(sum(abs(Kf-Kw)**2))
   if (nrm>0._DP) resid=resid/nrm
   deallocate(H,T,Kf)
   ierr=0
 end subroutine TDDFT_Chi_static_nq_contract
 !
 ! BSEChiOut= "nqsg-res": the inverse of the pair functions taken per G, as on the UCF slides
 ! (Phi(k1 v1; k2 c2; G) -> Phi^-1, an (n_k n_v) x (n_k n_c) matrix at each G).
 ! X(:,:,G) is the square matrix of the pair functions of all (valence state i1, conduction
 ! state i2) pairs at plane wave G, in the convention of the Chi vertices: X(iv(t),ic(t),G) is
 ! v(G,t) for the transitions t of the BSE. X is single precision, as the wavefunctions it comes
 ! from (half the memory of the largest array of "nqsg-res"); each G is inverted in double:
 !   Y = X(:,:,G)^-1,   vp(t,G) = Y(ic(t),iv(t)),
 ! the entry of the inverse that belongs to transition t (sum_i2 X(i1,i2) Y(i2,i1') = delta).
 ! It inverts within one G: sum_G vp(t,G) v(G,t') = delta_tt' does not follow, and
 ! dev = ||vp v - 1||/||1|| (Frobenius, ||1|| = sqrt(nh)) says how far it is.
 ! rcmin: the smallest reciprocal condition number (1-norm) of the X(:,:,G).
 ! Optional, per G: rc_g, that rcond; vp_g, max_t |vp(t,G)| |v(G,t)| (how much the inverse
 ! entries exceed the 1/v of reading (a), 1 for a diagonal X).
 ! ierr: 20 sizes or indices, 23 a singular X(:,:,G), 40 LAPACK
 !
 recursive subroutine TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,ierr,rc_g,vp_g)
   complex(SP), intent(in)  :: X(:,:,:)
   integer,     intent(in)  :: iv(:),ic(:)
   complex(DP), intent(out) :: vp(:,:)
   real(DP),    intent(out) :: rcmin,dev
   integer,     intent(out) :: ierr
   real(DP),    intent(out), optional :: rc_g(:),vp_g(:)
   complex(DP), allocatable :: Y(:,:),work(:),cw(:),P(:,:)
   real(DP),    allocatable :: rw(:)
   integer,     allocatable :: ipiv(:)
   real(DP) :: anorm,rc
   integer  :: na,ng,nh,ig,t,i,info,lwork,err_g
   vp=zero; rcmin=0._DP; dev=1._DP
   na=size(X,1); ng=size(X,3); nh=size(iv)
   ierr=20
   if (na<1.or.ng<1.or.nh<1.or.size(X,2)/=na.or.size(ic)/=nh.or.any(shape(vp)/=(/nh,ng/))) return
   if (any(iv<1).or.any(iv>na).or.any(ic<1).or.any(ic>na)) return
   if (present(rc_g)) then
     if (size(rc_g)/=ng) return
     rc_g=0._DP
   endif
   if (present(vp_g)) then
     if (size(vp_g)/=ng) return
     vp_g=0._DP
   endif
   lwork=64*na
   rcmin=huge(1._DP)
   err_g=0
   !$omp parallel default(shared) private(ig,Y,ipiv,work,cw,rw,anorm,rc,info,t)
   allocate(Y(na,na),ipiv(na),work(lwork),cw(2*na),rw(2*na))
   !$omp do schedule(dynamic) reduction(min:rcmin) reduction(max:err_g)
   do ig=1,ng
     Y=cmplx(X(:,:,ig),kind=DP)
     anorm=maxval(sum(abs(Y),dim=1))
     call zgetrf(na,na,Y,na,ipiv,info)
     if (info>0) then
       err_g=max(err_g,23)
       cycle
     else if (info<0) then
       err_g=max(err_g,40)
       cycle
     endif
     call zgecon('1',na,Y,na,anorm,rc,cw,rw,info)
     if (info/=0) err_g=max(err_g,40)
     rcmin=min(rcmin,rc)
     if (present(rc_g)) rc_g(ig)=rc
     call zgetri(na,Y,na,ipiv,work,lwork,info)
     if (info/=0) then
       err_g=max(err_g,40)
       cycle
     endif
     do t=1,nh
       vp(t,ig)=Y(ic(t),iv(t))
       if (present(vp_g)) vp_g(ig)=max(vp_g(ig),abs(vp(t,ig)*cmplx(X(iv(t),ic(t),ig),kind=DP)))
     enddo
   enddo
   !$omp end do
   deallocate(Y,ipiv,work,cw,rw)
   !$omp end parallel
   ierr=err_g
   if (ierr/=0) return
   ! vp v - 1, with v(G,t) = X(iv(t),ic(t),G)
   allocate(P(nh,nh))
   P=zero
   do t=1,nh
     do i=1,nh
       do ig=1,ng
         P(i,t)=P(i,t)+vp(i,ig)*cmplx(X(iv(t),ic(t),ig),kind=DP)
       enddo
     enddo
     P(t,t)=P(t,t)-one
   enddo
   dev=sqrt(sum(abs(P)**2)/real(nh,DP))
   deallocate(P)
 end subroutine TDDFT_Chi_perG_inverse
 !
 ! BSEChiOut= "nqsa-res": reading (a) of the slides, the inverse element by element,
 ! vp(t,G) = 1/v(G,t) (what the per-G inverse gives when the cross-k pairs vanish).
 ! vratio = min |v| / max |v| over the transitions and G. ierr: 20 sizes, 24 a zero v(G,t)
 !
 recursive subroutine TDDFT_Chi_elementwise_inverse(v,vp,vratio,ierr)
   complex(DP), intent(in)  :: v(:,:)
   complex(DP), intent(out) :: vp(:,:)
   real(DP),    intent(out) :: vratio
   integer,     intent(out) :: ierr
   real(DP) :: vmax
   vp=zero; vratio=0._DP
   ierr=20
   if (size(v)<1.or.any(shape(vp)/=(/size(v,2),size(v,1)/))) return
   ierr=24
   vmax=maxval(abs(v))
   if (.not.vmax>0._DP.or.any(abs(v)<=tiny(1._DP)*vmax)) return
   vp=transpose(one/v)
   vratio=minval(abs(v))/vmax
   ierr=0
 end subroutine TDDFT_Chi_elementwise_inverse
 !
 recursive subroutine TDDFT_Chi_kernel_from_response(chi0,chib,d,exch,fxc,P,rcond,ierr,exch_head,rcond_P)
   ! fxc = chi0^-1 - P^-1 with P^-1 = chib^-1 + vbar, vbar = diag(0, d_G^2) when the
   ! response chib contains the exchange (Lbar) of the BSE. Inversions are done on the
   ! Coulomb-symmetrized matrices x~ = D x D, D = diag(d), as in Chi_fxc:
   !   P~^-1 = chib~^-1 + J, J = diag(0,1,..,1),  fxc = D (chi0~^-1 - P~^-1) D.
   ! exch_head (optional, default .FALSE.): the BSE exchange includes G=0 (Lkind=full, or
   ! "default" with a Coulomb cutoff at q>1), so vbar = v and J = 1.
   ! d = sqrt(4 pi)/bare_qpg is complex with a cut Coulomb (v_cut < 0 gives an imaginary
   ! d), exactly as the BSE exchange divides by bare_qpg**2.
   ! rcond = reciprocal condition numbers of chi0~ and chib~; rcond_P (optional) that of P~^-1.
   complex(DP), intent(in)  :: chi0(:,:),chib(:,:)
   complex(DP), intent(in)  :: d(:)
   logical,     intent(in)  :: exch
   logical,     intent(in), optional :: exch_head
   complex(DP), intent(out) :: fxc(:,:),P(:,:)
   real(DP),    intent(out) :: rcond(2)
   integer,     intent(out) :: ierr
   real(DP),    intent(out), optional :: rcond_P
   complex(DP), allocatable :: A(:,:),B(:,:)
   real(DP) :: rcP
   integer :: ng,i,j
   ! ierr: 20 sizes, 31/32 singular chi0/chib, 33 singular P^-1
   ng=size(d)
   fxc=zero; P=zero; rcond=0._DP
   if (present(rcond_P)) rcond_P=0._DP
   ierr=20
   if (any(shape(chi0)/=(/ng,ng/)).or.any(shape(chib)/=(/ng,ng/)).or.&
&      any(shape(fxc)/=(/ng,ng/)).or.any(shape(P)/=(/ng,ng/))) return
   allocate(A(ng,ng),B(ng,ng))
   do j=1,ng
     do i=1,ng
       A(i,j)=d(i)*chi0(i,j)*d(j)
       B(i,j)=d(i)*chib(i,j)*d(j)
     enddo
   enddo
   call invert(A,rcond(1),ierr)
   if (ierr/=0) then; ierr=31; goto 1; endif
   call invert(B,rcond(2),ierr)
   if (ierr/=0) then; ierr=32; goto 1; endif
   if (exch) then
     do i=2,ng
       B(i,i)=B(i,i)+one
     enddo
     if (present(exch_head)) then
       if (exch_head) B(1,1)=B(1,1)+one
     endif
   endif
   do j=1,ng
     do i=1,ng
       fxc(i,j)=d(i)*(A(i,j)-B(i,j))*d(j)
     enddo
   enddo
   A=B
   call invert(A,rcP,ierr)
   if (ierr/=0) then; ierr=33; goto 1; endif
   do j=1,ng
     do i=1,ng
       P(i,j)=A(i,j)/(d(i)*d(j))
     enddo
   enddo
   ierr=0
1  if (present(rcond_P)) then
     rcond_P=0._DP
     if (ierr==0) rcond_P=rcP
   endif
   deallocate(A,B)
 contains
   recursive subroutine invert(Mx,rc,err)
     complex(DP), intent(inout) :: Mx(:,:)
     real(DP),    intent(out)   :: rc
     integer,     intent(out)   :: err
     integer :: ipv(size(Mx,1)),info,m,lw
     complex(DP) :: wq(1)
     complex(DP), allocatable :: wk(:)
     real(DP) :: anorm,rwk(2*size(Mx,1))
     complex(DP) :: cwk(2*size(Mx,1))
     m=size(Mx,1)
     anorm=maxval(sum(abs(Mx),dim=1))
     err=1
     call zgetrf(m,m,Mx,m,ipv,info)
     if (info/=0) return
     call zgecon('1',m,Mx,m,anorm,rc,cwk,rwk,info)
     call zgetri(m,Mx,m,ipv,wq,-1,info)
     lw=max(1,int(real(wq(1))))
     allocate(wk(lw))
     call zgetri(m,Mx,m,ipv,wk,lw,info)
     deallocate(wk)
     if (info==0) err=0
   end subroutine invert
 end subroutine TDDFT_Chi_kernel_from_response
end module TDDFT_Chi_dynamic_m
