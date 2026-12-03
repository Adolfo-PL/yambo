!
! License-Identifier: GPL
!
! Copyright (C) 2026 Adolfo Partida
!
! Authors: Adolfo Partida, with AI assistance (Claude Code)
!
program test_chi_dynamic
  ! Checks TDDFT_Chi_dynamic_m against two independent references:
  !  1. the pair-space Dyson equation solved in G space, chi=[chi0^-1-fxc]^-1,
  !     for an arbitrary complex, non-Hermitian fxc(z) (coupling and TDA);
  !  2. Yambo's static machinery: the matrix K_stored_in_a_big_matrix assembles
  !     and the Lorentzian sums of K_diago_response_functions, for a static
  !     Hermitian fxc that is real in real space.
  use pars, only: SP,DP
  use TDDFT_Chi_dynamic_m, only: TDDFT_Chi_dynamic_kernel,TDDFT_Chi_dynamic_response,&
&   TDDFT_Chi_pair_response,TDDFT_Chi_pair_bubble,TDDFT_Chi_kernel_from_response,&
&   TDDFT_Chi_full_response,TDDFT_Chi_full_bubble,TDDFT_Chi_full_dynamic_response,&
&   TDDFT_Chi_mdr_response,TDDFT_Chi_kernel_mdr,TDDFT_Chi_exchange_free_split,TDDFT_Chi_first_order_kernel,&
&   TDDFT_Chi_spectral_setup,TDDFT_Chi_spectral_response,TDDFT_Chi_static_nq_kernel,&
&   TDDFT_Chi_static_nq_contract,TDDFT_Chi_perG_inverse,TDDFT_Chi_elementwise_inverse
  implicit none
  integer, parameter :: m=3,ng=2*m+1,nt=5
  complex(DP), parameter :: ci=(0._DP,1._DP),zero=(0._DP,0._DP)
  integer :: minus(ng),ig,jg,it,jt,ierr,iz,failures
  real(DP) :: delta(nt),s(nt),worst
  complex(DP) :: rho_r(ng,nt),rho_c(ng,nt),fxc(ng,ng),z(3),resp,ref
  complex(DP) :: a(nt),b(nt),H0(nt,nt),H0c(2*nt,2*nt)
  complex(DP) :: chi0(ng,ng)

  failures=0
  z=[cmplx(0.3_DP,0.05_DP,kind=DP),cmplx(1.7_DP,0.1_DP,kind=DP),cmplx(-0.9_DP,0.02_DP,kind=DP)]
  call random_seed(put=[(17*ig+3,ig=1,64)])
  ! G list: 0, then pairs (+g,-g) so that minus(ig) is the index of -G.
  minus(1)=1
  do ig=1,m
    minus(2*ig)=2*ig+1
    minus(2*ig+1)=2*ig
  enddo
  do it=1,nt
    delta(it)=0.8_DP+0.35_DP*it
    s(it)=1._DP
  enddo

  ! ---------------------------------------------------------------------
  ! 1. Exact pair-space identity for a generic complex fxc(z)
  ! ---------------------------------------------------------------------
  call random_vertices(rho_r)
  call random_vertices(rho_c)
  do iz=1,size(z)
    call random_matrix(fxc)
    ! Yambo form: b = rho_r(0), a = conj(b); the de-excitation head is conj(b).
    b=rho_r(1,:)
    a=conjg(b)
    rho_c(1,:)=a
    ! Head of the full response, coupling: [chi0^-1 - fxc]^-1 (0,0)
    chi0=build_chi0(z(iz))
    ref=dyson_head(chi0,fxc)
    H0c=zero
    do it=1,nt
      H0c(it,it)=delta(it)
      H0c(nt+it,nt+it)=-delta(it)
    enddo
    call TDDFT_Chi_dynamic_response(z(iz),H0c,fxc,rho_r,rho_c,s,1._DP,a,b,.TRUE.,resp,ierr)
    call check('coupling = G-space Dyson (generic complex fxc)',ierr,resp,ref)
    ! TDA: the same identity without the resonant/anti-resonant mixing
    ref=tda_head(z(iz),fxc)
    H0=zero
    do it=1,nt
      H0(it,it)=delta(it)
    enddo
    call TDDFT_Chi_dynamic_response(z(iz),H0,fxc,rho_r,rho_c,s,1._DP,a,b,.FALSE.,resp,ierr)
    call check('TDA = block-diagonal pair Dyson (generic complex fxc)',ierr,resp,ref)
  enddo

  ! Exchange-like static H0 blocks and s/=1, c/=1 still follow the pair Dyson form
  call static_structure_checks()

  ! ---------------------------------------------------------------------
  ! 3. Error reporting
  ! ---------------------------------------------------------------------
  call TDDFT_Chi_dynamic_response(z(1),H0c,fxc,rho_r,rho_c,s,1._DP,a,b,.FALSE.,resp,ierr)
  if (ierr/=20) then
    print *,'FAIL: wrong H0 size not reported, ierr=',ierr
    failures=failures+1
  else
    print *,'PASS: wrong H0 size reported'
  endif
  call TDDFT_Chi_dynamic_response(z(1),H0,fxc(:ng-1,:ng-1),rho_r,rho_c,s,1._DP,a,b,.FALSE.,resp,ierr)
  if (ierr/=12) then
    print *,'FAIL: vertex/fxc size mismatch not reported, ierr=',ierr
    failures=failures+1
  else
    print *,'PASS: vertex/fxc size mismatch reported'
  endif

  call threaded_check()

  call export_chain_checks()

  call full_space_checks()

  call mdr_checks()

  call nq_checks(.TRUE.)
  call nq_checks(.FALSE.)

  call nqs_checks(.TRUE.)
  call nqs_checks(.FALSE.)

  call nqsg_checks()

  call spectral_checks()

  if (failures>0) then
    print *,failures,' check(s) failed'
    error stop 1
  endif
  print *,'all dynamic Casida checks passed'

contains

  subroutine random_vertices(v)
    complex(DP), intent(out) :: v(:,:)
    real(DP) :: re(size(v,1),size(v,2)),im(size(v,1),size(v,2))
    call random_number(re)
    call random_number(im)
    v=cmplx(re-0.5_DP,im-0.5_DP,kind=DP)
  end subroutine

  subroutine random_matrix(f)
    complex(DP), intent(out) :: f(:,:)
    real(DP) :: re(size(f,1),size(f,2)),im(size(f,1),size(f,2))
    call random_number(re)
    call random_number(im)
    f=cmplx(re-0.5_DP,im-0.5_DP,kind=DP)
  end subroutine

  function build_chi0(zz) result(c0)
    ! chi0 = sum_t rho_r rho_r^H/(z-D) - rho_c rho_c^H/(z+D)
    complex(DP), intent(in) :: zz
    complex(DP) :: c0(ng,ng)
    integer :: i,j,t
    c0=zero
    do t=1,nt
      do j=1,ng
        do i=1,ng
          c0(i,j)=c0(i,j)+rho_r(i,t)*conjg(rho_r(j,t))/(zz-delta(t))&
&                        -rho_c(i,t)*conjg(rho_c(j,t))/(zz+delta(t))
        enddo
      enddo
    enddo
  end function

  function dyson_head(c0,f) result(h)
    complex(DP), intent(in) :: c0(:,:),f(:,:)
    complex(DP) :: h,work(ng,ng),lw(4*ng)
    integer :: ipiv(ng),info
    work=c0
    call zgetrf(ng,ng,work,ng,ipiv,info)
    call zgetri(ng,work,ng,ipiv,lw,size(lw),info)
    work=work-f
    call zgetrf(ng,ng,work,ng,ipiv,info)
    call zgetri(ng,work,ng,ipiv,lw,size(lw),info)
    h=work(1,1)
  end function

  function tda_head(zz,f) result(h)
    ! r^T (z-D-Krr)^-1 conj(r) - rc^T (z+D+Kcc)^-1 conj(rc), K_xy = rho_x^H f rho_y
    complex(DP), intent(in) :: zz,f(:,:)
    complex(DP) :: h,M(nt,nt),x(nt)
    integer :: ipiv(nt),info,t
    M=-matmul(conjg(transpose(rho_r)),matmul(f,rho_r))
    do t=1,nt
      M(t,t)=M(t,t)+zz-delta(t)
    enddo
    x=conjg(rho_r(1,:))
    call zgesv(nt,1,M,nt,ipiv,x,nt,info)
    h=sum(rho_r(1,:)*x)
    M=matmul(conjg(transpose(rho_c)),matmul(f,rho_c))
    do t=1,nt
      M(t,t)=M(t,t)+zz+delta(t)
    enddo
    x=conjg(rho_c(1,:))
    call zgesv(nt,1,M,nt,ipiv,x,nt,info)
    h=h-sum(rho_c(1,:)*x)
  end function

  subroutine static_structure_checks()
    ! A static fxc that is Hermitian and real in real space, f(-G,-G')=conj f(G,G'),
    ! and de-excitation vertices rho_c(G)=conj(rho_r(-G)): then Kf_cc=conj(Kf_rr)
    ! and Kf_rc is symmetric, which is what K_stored_in_a_big_matrix assumes.
    complex(DP) :: f(ng,ng),fs(ng,ng),Kx(nt,nt),Cx(nt,nt),Krr(nt,nt),Krc(nt,nt),Kcc(nt,nt),Kcr(nt,nt)
    complex(DP) :: R(nt,nt),C(nt,nt),BS_mat(2*nt,2*nt),H(nt,nt),zz,refs,A2(2*nt),B2(2*nt)
    complex(DP) :: VR(2*nt,2*nt),VL(2*nt,2*nt),E(2*nt),work(8*nt),x(2*nt),ov(2*nt,2*nt)
    real(DP) :: sq(nt),Ereal(nt),rwork(4*nt),c_fac
    integer :: i,j,t,info,ipiv(2*nt),lam
    call random_matrix(f)
    ! Hermitian and f(-G,-G')=conj(f(G,G'))
    f=0.5_DP*(f+conjg(transpose(f)))
    do j=1,ng
      do i=1,ng
        fs(i,j)=0.5_DP*(f(i,j)+conjg(f(minus(i),minus(j))))
      enddo
    enddo
    f=fs
    call random_vertices(rho_r)
    do t=1,nt
      do i=1,ng
        rho_c(i,t)=conjg(rho_r(minus(i),t))
      enddo
    enddo
    do t=1,nt
      sq(t)=sqrt(0.5_DP+0.25_DP*t)
    enddo
    c_fac=0.37_DP
    ! Static exchange-like part: Hermitian resonant block, symmetric coupling block
    call random_matrix(Kx)
    Kx=0.5_DP*(Kx+conjg(transpose(Kx)))
    call random_matrix(Cx)
    Cx=0.5_DP*(Cx+transpose(Cx))
    call TDDFT_Chi_dynamic_kernel(f,rho_r,rho_r,sq,c_fac,Krr,info)
    call TDDFT_Chi_dynamic_kernel(f,rho_r,rho_c,sq,c_fac,Krc,info)
    call TDDFT_Chi_dynamic_kernel(f,rho_c,rho_c,sq,c_fac,Kcc,info)
    call TDDFT_Chi_dynamic_kernel(f,rho_c,rho_r,sq,c_fac,Kcr,info)
    worst=max(maxval(abs(Kcc-conjg(Krr))),maxval(abs(Krc-transpose(Krc))),maxval(abs(Kcr-conjg(transpose(Krc)))))
    if (worst>1.E-12_DP) then
      print *,'FAIL: static fxc symmetries of the projected blocks',worst
      failures=failures+1
    else
      print *,'PASS: static fxc gives Kcc=conj(Krr), symmetric Krc, Kcr=Krc^H'
    endif
    ! Yambo residual vectors: a=d sqrt(f), b=conj(d) sqrt(f)
    b=cmplx([(0.3_DP*t,t=1,nt)],[(0.2_DP-0.1_DP*t,t=1,nt)],kind=DP)
    a=b
    b=conjg(a)
    ! f=sq**2; residual vectors carry sqrt(f)
    a=a*sq
    b=b*sq
    zz=cmplx(1.9_DP,0.07_DP,kind=DP)
    ! --- TDA: K_diago_response_functions on the eigenpairs of R=H0+Krr
    R=Kx
    do t=1,nt
      R(t,t)=R(t,t)+delta(t)
    enddo
    H=R+Krr
    call zheev('V','U',nt,H,nt,Ereal,work,size(work),rwork,info)
    refs=zero
    do lam=1,nt
      ! BS_R_right = sum_j conjg(d_j) sqrt(f_j) V(j,lam) = b^T V ; R_left = conjg(R_right)
      refs=refs+abs(sum(b*H(:,lam)))**2/(zz-Ereal(lam))-abs(sum(b*H(:,lam)))**2/(zz+Ereal(lam))
    enddo
    call TDDFT_Chi_dynamic_response(zz,R,f,rho_r,rho_c,sq,c_fac,a,b,.FALSE.,resp,ierr)
    call check('TDA static limit = K_diago_response_functions (with mirror)',ierr,resp,refs)
    ! --- Coupling: BS_mat as K_stored_in_a_big_matrix fills it from R and C blocks
    R=R+Krr
    C=ci*(Cx+Krc)
    BS_mat=zero
    do i=1,nt
      do j=i,nt
        BS_mat(i,j)=R(i,j)
        BS_mat(j,i)=conjg(R(i,j))
        BS_mat(i+nt,j+nt)=-conjg(R(i,j))
        BS_mat(j+nt,i+nt)=-R(i,j)
        BS_mat(i,j+nt)=C(i,j)
        BS_mat(j+nt,i)=-conjg(C(i,j))
        BS_mat(j,i+nt)=C(i,j)
        BS_mat(i+nt,j)=-conjg(C(i,j))
      enddo
    enddo
    ! Lorentzian sum over the non-Hermitian eigenpairs, as K_diago_left/right_residuals
    VR=BS_mat
    call zgeev('V','V',2*nt,VR,2*nt,E,VL,2*nt,H0c,2*nt,work,size(work),rwork,info)
    VR=H0c
    ov=matmul(conjg(transpose(VL)),VR)
    call inv(ov)
    A2(:nt)=a
    A2(nt+1:)=ci*b
    B2(:nt)=b
    B2(nt+1:)=ci*a
    x=matmul(conjg(transpose(VL)),A2)
    x=matmul(ov,x)
    refs=zero
    do lam=1,2*nt
      refs=refs+sum(B2*VR(:,lam))*x(lam)/(zz-E(lam))
    enddo
    ! Dynamic solver with the static part (energies, exchange) in H0 and fxc apart
    H0c=zero
    R=Kx
    do t=1,nt
      R(t,t)=R(t,t)+delta(t)
    enddo
    C=ci*Cx
    do i=1,nt
      do j=i,nt
        H0c(i,j)=R(i,j)
        H0c(j,i)=conjg(R(i,j))
        H0c(i+nt,j+nt)=-conjg(R(i,j))
        H0c(j+nt,i+nt)=-R(i,j)
        H0c(i,j+nt)=C(i,j)
        H0c(j+nt,i)=-conjg(C(i,j))
        H0c(j,i+nt)=C(i,j)
        H0c(i+nt,j)=-conjg(C(i,j))
      enddo
    enddo
    call TDDFT_Chi_dynamic_response(zz,H0c,f,rho_r,rho_c,sq,c_fac,a,b,.TRUE.,resp,ierr)
    call check('coupling static limit = K_stored matrix + non-Hermitian Lorentzian sum',ierr,resp,refs)
    ! and directly against the resolvent of the static BS_mat
    VR=-BS_mat
    do i=1,2*nt
      VR(i,i)=VR(i,i)+zz
    enddo
    x=A2
    call zgesv(2*nt,1,VR,2*nt,ipiv,x,2*nt,info)
    call check('coupling static limit = B^T (z-BS_mat)^-1 A',ierr,resp,sum(B2*x))
  end subroutine

  subroutine threaded_check()
    ! Same frequencies solved serially and from OpenMP threads (K_Chi_dynamic loop)
    integer, parameter :: nz=16
    complex(DP) :: zs(nz),r_serial(nz),r_thread(nz),Hc(2*nt,2*nt),f(ng,ng,nz)
    integer :: i,e(nz),t
    Hc=zero
    do t=1,nt
      Hc(t,t)=delta(t)
      Hc(nt+t,nt+t)=-delta(t)
    enddo
    do i=1,nz
      zs(i)=cmplx(0.25_DP*i,0.05_DP,kind=DP)
      call random_matrix(f(:,:,i))
      call TDDFT_Chi_dynamic_response(zs(i),Hc,f(:,:,i),rho_r,rho_c,s,1._DP,a,b,.TRUE.,r_serial(i),e(i))
    enddo
    !$omp parallel do schedule(dynamic)
    do i=1,nz
      call TDDFT_Chi_dynamic_response(zs(i),Hc,f(:,:,i),rho_r,rho_c,s,1._DP,a,b,.TRUE.,r_thread(i),e(i))
    enddo
    !$omp end parallel do
    if (any(e/=0).or.maxval(abs(r_thread-r_serial))>1.E-12_DP*maxval(abs(r_serial))) then
      print *,'FAIL: threaded frequency loop differs from the serial one'
      failures=failures+1
    else
      print *,'PASS: threaded frequency loop reproduces the serial results'
    endif
  end subroutine

  subroutine export_chain_checks()
    ! BSEChiOut chain: a BSE-like matrix M (QP energies, exchange with vbar, a random
    ! "W" part) -> its G-resolved response chib -> fxc = chi_ref^-1 - chib^-1 - vbar ->
    ! Casida with the reference energies, the exchange and fxc must return chib (head),
    ! for the QP ("exc") and the KS ("full") reference.
    complex(DP) :: M(2*nt,2*nt),M0(2*nt,2*nt),H0x(2*nt,2*nt),Kb(nt,nt),Rw(nt,nt),Cw(nt,nt)
    complex(DP) :: chib(ng,ng),chi0(ng,ng),bub(ng,ng),f(ng,ng),Pm(ng,ng),vb(ng,ng),zz,work(ng,ng)
    complex(DP) :: Krr(nt,nt),Krc(nt,nt),Kcr(nt,nt),Kcc(nt,nt)
    real(DP) :: sq(nt),dq(nt),dks(nt),rc(2),c_fac,worst
    complex(DP) :: d(ng)
    integer :: t,i,iz,info,ipv(ng),iref,ns,isub(ng)
    complex(DP), allocatable :: cs(:,:),bs(:,:),fs(:,:),ps(:,:),ws(:,:)
    complex(DP) :: lw(4*ng),zs(3)
    call random_vertices(rho_r)
    call random_vertices(rho_c)
    rho_c(1,:)=conjg(rho_r(1,:))
    c_fac=0.37_DP
    do t=1,nt
      sq(t)=sqrt(0.6_DP+0.2_DP*t)
      dks(t)=0.8_DP+0.35_DP*t
      dq(t)=dks(t)+0.45_DP
    enddo
    call random_matrix(Rw)
    Rw=-0.2_DP*(Rw+conjg(transpose(Rw)))
    call random_matrix(Cw)
    Cw=0.1_DP*(Cw+transpose(Cw))
    zs=[cmplx(0._DP,0._DP,kind=DP),cmplx(1.3_DP,0.05_DP,kind=DP),cmplx(2.9_DP,0.1_DP,kind=DP)]
    do iref=1,5
      ! iref 1: QP reference, 2: KS reference, 3: QP reference with a cut Coulomb whose
      ! v_cut(G) < 0 for some G (imaginary d = sqrt(4 pi)/bare_qpg, as in Yambo),
      ! 4: finite q with the G=0 exchange kept (Lkind="full"): v instead of vbar
      ! 5: BSEGinplane: exchange masked on some G (3 and 5); kernel from the block of the
      !    other G, embedded with zeros (the masked block closes the Dyson equation)
      d(1)=40._DP
      if (iref==4) d(1)=3._DP
      do i=2,ng
        d(i)=1.5_DP/sqrt(real(i,DP))
      enddo
      if (iref==3) then
        d(3)=ci*d(3)
        d(5)=ci*d(5)
      endif
      vb=zero
      do i=2,ng
        vb(i,i)=d(i)**2
      enddo
      if (iref==4) vb(1,1)=d(1)**2
      ns=0
      do i=1,ng
        if (iref==5.and.(i==3.or.i==5)) then
          vb(i,i)=zero
          cycle
        endif
        ns=ns+1
        isub(ns)=i
      enddo
      call TDDFT_Chi_dynamic_kernel(vb,rho_r,rho_r,sq,c_fac,Krr,info)
      call TDDFT_Chi_dynamic_kernel(vb,rho_r,rho_c,sq,c_fac,Krc,info)
      call TDDFT_Chi_dynamic_kernel(vb,rho_c,rho_r,sq,c_fac,Kcr,info)
      call TDDFT_Chi_dynamic_kernel(vb,rho_c,rho_c,sq,c_fac,Kcc,info)
      ! BSE matrix: QP energies, exchange, W part; reference energies for the kernel
      M=zero
      M(:nt,:nt)=Krr+Rw
      M(:nt,nt+1:)=ci*(Krc+Cw)
      M(nt+1:,:nt)=ci*(Kcr+conjg(transpose(Cw)))
      M(nt+1:,nt+1:)=-(Kcc+conjg(Rw))
      do t=1,nt
        M(t,t)=M(t,t)+dq(t)
        M(nt+t,nt+t)=M(nt+t,nt+t)-dq(t)
      enddo
      do iz=1,size(zs)
        zz=zs(iz)
        call TDDFT_Chi_pair_response(zz,M,rho_r,rho_c,sq,c_fac,chib,info)
        if (info/=0) then
          print *,'FAIL: pair response error',info
          failures=failures+1
          cycle
        endif
        if (iref/=2) then
          call TDDFT_Chi_pair_bubble(zz,dq,rho_r,rho_c,sq,c_fac,chi0)
        else
          call TDDFT_Chi_pair_bubble(zz,dks,rho_r,rho_c,sq,c_fac,chi0)
        endif
        if (iref/=5) then
          call TDDFT_Chi_kernel_from_response(chi0,chib,d,.TRUE.,f,Pm,rc,info,exch_head=(iref==4))
        else
          allocate(cs(ns,ns),bs(ns,ns),fs(ns,ns),ps(ns,ns),ws(ns,ns))
          cs=chi0(isub(:ns),isub(:ns))
          bs=chib(isub(:ns),isub(:ns))
          call TDDFT_Chi_kernel_from_response(cs,bs,d(isub(:ns)),.TRUE.,fs,ps,rc,info)
          f=zero
          Pm=zero
          f(isub(:ns),isub(:ns))=fs
          Pm(isub(:ns),isub(:ns))=ps
          ! P^-1 = chib^-1 + vbar on the kept block
          ws=ps
          call inv(ws)
          ws=ws-vb(isub(:ns),isub(:ns))
          call inv(ws)
          worst=maxval(abs(ws-bs))/maxval(abs(bs))
          if (worst>1.E-9_DP) then
            print *,'FAIL: in-plane block: P^-1 /= chib^-1 + vbar',worst
            failures=failures+1
          endif
          deallocate(cs,bs,fs,ps,ws)
        endif
        if (info/=0) then
          print *,'FAIL: kernel_from_response error',info
          failures=failures+1
          cycle
        endif
        ! P^-1 = chib^-1 + vbar (iref 5: checked on the kept block above)
        if (iref==5) goto 10
        work=Pm
        call zgetrf(ng,ng,work,ng,ipv,info)
        call zgetri(ng,work,ng,ipv,lw,size(lw),info)
        work=work-vb
        call zgetrf(ng,ng,work,ng,ipv,info)
        call zgetri(ng,work,ng,ipv,lw,size(lw),info)
        worst=maxval(abs(work-chib))/maxval(abs(chib))
        if (iz==1.and.iref==1) then
          ! the response of M without its kernel is the bubble
          M0=zero
          do t=1,nt
            M0(t,t)=dq(t)
            M0(nt+t,nt+t)=-dq(t)
          enddo
          call TDDFT_Chi_pair_response(cmplx(0.7_DP,0.02_DP,kind=DP),M0,rho_r,rho_c,sq,c_fac,chib,info)
          call TDDFT_Chi_pair_bubble(cmplx(0.7_DP,0.02_DP,kind=DP),dq,rho_r,rho_c,sq,c_fac,bub)
          call check('pair response of diag(E,-E) = pair bubble',info,bub(2,3),chib(2,3))
          call TDDFT_Chi_pair_response(zz,M,rho_r,rho_c,sq,c_fac,chib,info)
        endif
        if (worst>1.E-9_DP) then
          print *,'FAIL: exported P does not satisfy P^-1 = chib^-1 + vbar',worst
          failures=failures+1
        endif
10      continue
        ! Casida: reference energies + exchange, fxc from the export
        H0x=zero
        H0x(:nt,:nt)=Krr
        H0x(:nt,nt+1:)=ci*Krc
        H0x(nt+1:,:nt)=ci*Kcr
        H0x(nt+1:,nt+1:)=-Kcc
        do t=1,nt
          if (iref/=2) then
            H0x(t,t)=H0x(t,t)+dq(t); H0x(nt+t,nt+t)=H0x(nt+t,nt+t)-dq(t)
          else
            H0x(t,t)=H0x(t,t)+dks(t); H0x(nt+t,nt+t)=H0x(nt+t,nt+t)-dks(t)
          endif
        enddo
        b=sq*rho_r(1,:)
        a=sq*conjg(rho_r(1,:))
        call TDDFT_Chi_dynamic_response(zz,H0x,f,rho_r,rho_c,sq,c_fac,a,b,.TRUE.,resp,info)
        if (iref==1) call check('export exc: Casida(QP, v, fxc) = BSE response head',info,c_fac*resp,chib(1,1))
        if (iref==2) call check('export full: Casida(KS, v, fxc) = BSE response head',info,c_fac*resp,chib(1,1))
        if (iref==3) call check('export exc, cut Coulomb (v<0 at some G): Casida = BSE head',info,c_fac*resp,chib(1,1))
        if (iref==4) call check('export exc, finite q, G=0 exchange (Lfull): Casida = BSE head',info,c_fac*resp,chib(1,1))
        if (iref==5) call check('export exc, BSEGinplane (masked G): Casida = BSE head',info,c_fac*resp,chib(1,1))
      enddo
    enddo
  end subroutine

  subroutine full_space_checks()
    ! Whole-transition-space routines (explicit anti-resonant transitions, finite q).
    ! 1. With the anti-resonant rows derived from the resonant ones, v = (v_r, v_c),
    !    s = (s, i s), E = (E, -E), d = (d, conj d), they are the pair routines.
    ! 2. Explicit anti-resonant rows with their own vertices, energies, occupations
    !    (f < 0) and oscillators, a BSE with exchange and an arbitrary W-like part:
    !    Casida with the exported kernel returns the BSE response, G-resolved.
    integer, parameter :: nh=2*nt
    complex(DP) :: M(nh,nh),Hx(nh,nh),Kx(nh,nh),Wp(nh,nh),V(ng,nh),sf(nh),df(nh),zz,vb(ng,ng)
    complex(DP) :: chib(ng,ng),chi_p(ng,ng),chi0(ng,ng),f(ng,ng),Pm(ng,ng),d(ng),r1,r2,worst_c
    real(DP) :: E(nh),fo(nh),sq(nt),rc(2),c_fac,worst
    integer :: t,i,iz,info
    c_fac=0.37_DP
    ! 1. pair (TR-derived) structure
    call random_vertices(rho_r)
    call random_vertices(rho_c)
    do t=1,nt
      sq(t)=sqrt(0.6_DP+0.2_DP*t)
      E(t)=0.8_DP+0.35_DP*t
      E(nt+t)=-E(t)
      sf(t)=sq(t)
      sf(nt+t)=ci*sq(t)
    enddo
    V(:,:nt)=rho_r
    V(:,nt+1:)=rho_c
    call random_matrix(M)
    do t=1,nh
      M(t,t)=M(t,t)+E(t)
    enddo
    zz=cmplx(1.3_DP,0.05_DP,kind=DP)
    call TDDFT_Chi_full_response(zz,M,V,sf,c_fac,chib,info)
    call TDDFT_Chi_pair_response(zz,M,rho_r,rho_c,sq,c_fac,chi_p,info)
    call check('full response = pair response for derived anti-resonant rows',info,chib(2,4),chi_p(2,4))
    call TDDFT_Chi_full_bubble(zz,E,V,sf,c_fac,chib)
    call TDDFT_Chi_pair_bubble(zz,E(:nt),rho_r,rho_c,sq,c_fac,chi_p)
    call check('full bubble = pair bubble for derived anti-resonant rows',0,chib(3,2),chi_p(3,2))
    call random_matrix(f)
    df(:nt)=conjg(rho_r(1,:))
    df(nt+1:)=rho_r(1,:)
    call TDDFT_Chi_full_dynamic_response(zz,M,f,V,sf,c_fac,df,r1,info)
    call TDDFT_Chi_dynamic_response(zz,M,f,rho_r,rho_c,sq,c_fac,sq*df(:nt),sq*conjg(df(:nt)),.TRUE.,r2,info)
    call check('full dynamic response = pair one for derived anti-resonant rows',info,r1,r2)
    ! 2. explicit anti-resonant rows
    call random_vertices(V)
    do t=1,nt
      fo(t)=0.6_DP+0.2_DP*t
      fo(nt+t)=-(0.5_DP+0.3_DP*t)
      E(t)=0.8_DP+0.35_DP*t
      E(nt+t)=-(0.9_DP+0.3_DP*t)
    enddo
    do i=1,nh
      sf(i)=sqrt(cmplx(fo(i),kind=DP))
    enddo
    if (abs(sf(nt+1)-ci*sqrt(-fo(nt+1)))>1.E-14_DP) then
      print *,'FAIL: sqrt of a negative occupation is not i sqrt|f|'
      failures=failures+1
    endif
    d(1)=40._DP
    do i=2,ng
      d(i)=1.5_DP/sqrt(real(i,DP))
    enddo
    vb=zero
    do i=2,ng
      vb(i,i)=d(i)**2
    enddo
    Kx=c_fac*matmul(conjg(transpose(V)),matmul(vb,V))
    do i=1,nh
      Kx(:,i)=Kx(:,i)*sf(i)
      Kx(i,:)=Kx(i,:)*sf(i)
    enddo
    call random_matrix(Wp)
    Wp=0.2_DP*Wp
    Hx=Kx
    do t=1,nh
      Hx(t,t)=Hx(t,t)+E(t)
    enddo
    M=Hx+Wp
    df=conjg(V(1,:))
    do iz=1,3
      zz=cmplx(0.4_DP+1.1_DP*iz,0.03_DP*iz,kind=DP)
      call TDDFT_Chi_full_response(zz,M,V,sf,c_fac,chib,info)
      call TDDFT_Chi_full_dynamic_response(zz,M,zero*f,V,sf,c_fac,df,r1,info)
      call check('explicit rows: BSE head response = G=0 element of chib',info,c_fac*r1,chib(1,1))
      call TDDFT_Chi_full_bubble(zz,E,V,sf,c_fac,chi0)
      call TDDFT_Chi_kernel_from_response(chi0,chib,d,.TRUE.,f,Pm,rc,info)
      if (info/=0) then
        print *,'FAIL: kernel_from_response (explicit rows) error',info
        failures=failures+1
        cycle
      endif
      call TDDFT_Chi_full_dynamic_response(zz,Hx,f,V,sf,c_fac,df,r1,info)
      call check('explicit rows: Casida(E, v, fxc) = BSE response head',info,c_fac*r1,chib(1,1))
      ! G-resolved: the Casida matrix with fxc gives chib for every G, G'
      Kx=c_fac*matmul(conjg(transpose(V)),matmul(f,V))
      do i=1,nh
        Kx(:,i)=Kx(:,i)*sf(i)
        Kx(i,:)=Kx(i,:)*sf(i)
      enddo
      call TDDFT_Chi_full_response(zz,Hx+Kx,V,sf,c_fac,chi_p,info)
      worst=maxval(abs(chi_p-chib))/maxval(abs(chib))
      worst_c=cmplx(worst,0._DP,kind=DP)
      call check('explicit rows: Casida G-resolved response = chib (max rel. dev.)',info,1._DP+worst_c,(1._DP,0._DP))
    enddo
  end subroutine

  subroutine mdr_checks()
    ! Marini-Del Sole-Rubio kernel (BSEChiOut= "mdr"), explicit rows, BSE with exchange Kx
    ! and a W-like part Wp. The exchange-free matrix is M - Kx = diag(E) + Wp.
    ! 1. Wp diagonal: MDR is exact (P and kernel equal the exported ones).
    ! 2. Off-diagonal Wp scaled by eps: P_MDR - P = O(eps^2) (first order in K_off).
    ! 3. Casida with the MDR kernel returns the head of (P_MDR^-1 - vbar)^-1.
    integer, parameter :: nh=2*nt
    complex(DP) :: M(nh,nh),Kx(nh,nh),Wp(nh,nh),Wd(nh,nh),Koff(nh,nh),Ed(nh),V(ng,nh),sf(nh),df(nh),zz
    complex(DP) :: chib(ng,ng),chi0(ng,ng),f(ng,ng),Pm(ng,ng),fm(ng,ng),Pmd(ng,ng),p0(ng,ng),dp1(ng,ng)
    complex(DP) :: vb(ng,ng),d(ng),r1,ch(ng,ng),e_c(2)
    real(DP) :: E(nh),fo(nh),rc(2),c_fac,eps(2),errs(2)
    integer :: t,i,ie,info
    c_fac=0.37_DP
    call random_vertices(V)
    do t=1,nt
      fo(t)=0.6_DP+0.2_DP*t
      fo(nt+t)=-(0.5_DP+0.3_DP*t)
      E(t)=0.8_DP+0.35_DP*t
      E(nt+t)=-(0.9_DP+0.3_DP*t)
    enddo
    do i=1,nh
      sf(i)=sqrt(cmplx(fo(i),kind=DP))
    enddo
    d(1)=40._DP
    do i=2,ng
      d(i)=1.5_DP/sqrt(real(i,DP))
    enddo
    vb=zero
    do i=2,ng
      vb(i,i)=d(i)**2
    enddo
    Kx=c_fac*matmul(conjg(transpose(V)),matmul(vb,V))
    do i=1,nh
      Kx(:,i)=Kx(:,i)*sf(i)
      Kx(i,:)=Kx(i,:)*sf(i)
    enddo
    call random_matrix(Wp)
    Wp=0.2_DP*Wp
    Wd=zero
    do t=1,nh
      Wd(t,t)=Wp(t,t)
    enddo
    df=conjg(V(1,:))
    zz=cmplx(1.6_DP,0.04_DP,kind=DP)
    eps=[0._DP,0._DP]
    do ie=0,2
      if (ie>0) eps(ie)=1.E-3_DP*ie
      Koff=Wp-Wd
      if (ie>0) Koff=eps(ie)*Koff
      if (ie==0) Koff=zero
      M=Kx+Wd+Koff
      do t=1,nh
        M(t,t)=M(t,t)+E(t)
        Ed(t)=E(t)+Wd(t,t)
      enddo
      call TDDFT_Chi_full_response(zz,M,V,sf,c_fac,chib,info)
      call TDDFT_Chi_full_bubble(zz,E,V,sf,c_fac,chi0)
      call TDDFT_Chi_kernel_from_response(chi0,chib,d,.TRUE.,f,Pm,rc,info)
      call TDDFT_Chi_mdr_response(zz,Ed,Koff,V,sf,c_fac,p0,dp1)
      call TDDFT_Chi_kernel_mdr(chi0,p0,dp1,d,fm,Pmd,rc,info)
      if (info/=0) then
        print *,'FAIL: kernel_mdr error',info
        failures=failures+1
        return
      endif
      if (ie==0) then
        call check('MDR with diagonal W = exact P (G=1,2)',info,Pmd(1,2),Pm(1,2))
        call check('MDR with diagonal W = exact fxc (G=2,3)',info,fm(2,3),f(2,3))
        ! 3. Casida with the MDR kernel: head of (P_MDR^-1 - vbar)^-1
        ch=Pmd
        call inv(ch)
        ch=ch-vb
        call inv(ch)
        call TDDFT_Chi_full_dynamic_response(zz,Kx+diag(E),fm,V,sf,c_fac,df,r1,info)
        call check('Casida(E, v, fxc_MDR) = head of (P_MDR^-1 - vbar)^-1',info,c_fac*r1,ch(1,1))
      else
        errs(ie)=maxval(abs(Pmd-Pm))/maxval(abs(Pm))
      endif
    enddo
    ! second order: doubling eps multiplies the error by 4
    e_c(1)=cmplx(errs(2)/errs(1),0._DP,kind=DP)
    if (abs(real(e_c(1))-4._DP)<0.2_DP) then
      print '(a,es9.2,a,f6.3)','PASS: MDR error is second order in K_off  err(eps)=',errs(1),'  err(2eps)/err(eps)=',real(e_c(1))
    else
      print '(a,2es10.2)','FAIL: MDR error not second order in K_off ',errs
      failures=failures+1
    endif
  end subroutine

  subroutine nq_checks(derived)
    ! BSEChiOut= "nq" and "mdr" through the routines K_Chi_export calls,
    ! TDDFT_Chi_exchange_free_split and TDDFT_Chi_first_order_kernel, on a coupled BSE matrix
    ! assembled with the rules of K_stored_in_a_big_matrix: diagonal real(K_ii) + E, resonant
    ! and anti-resonant blocks Hermitian, coupling blocks i C mirrored as -conj.
    ! derived: anti-resonant rows derived from the resonant ones (q=0), v_c(G) = conj(v_r(-G)),
    ! s = (s, i s), E = (E, -E), anti-resonant block -conj(R), symmetric C. Otherwise explicit
    ! anti-resonant rows (finite q) with their own vertices, energies and occupations f < 0.
    ! The kernel G set S leaves out the pair (6,7) (as BSEGinplane), the exchange acts on S
    ! without G=0, and the pair (4,5) has an imaginary Coulomb factor d (cut Coulomb, v_cut < 0).
    ! References are built term by term from the W blocks alone:
    ! 1. the split: Wd = diagonal of the W part; "nq": Koff = W part, Ed = E; "mdr": Koff = its
    !    off-diagonal, Ed = E + Wd
    ! 2. fxc_NQ = chi0^-1 T2 chi0^-1 on S,
    !    T2(G,G') = c sum_AB s_A v(G,A) W_AB s_B conj(v(G',B)) / ((E_A - z)(E_B - z))
    ! 3. fxc_MDR = chi0^-1 - p0^-1 + p0^-1 dP1 p0^-1 on S, p0 and dP1 with Ed = E + Wd
    ! 4. W with zero diagonal: both modes give the same kernel. With the diagonal, the MDR
    !    kernel must fail check 2 (the check tells the two apart)
    ! 5. first order: the exact kernel of the BSE with eps W is eps fxc_NQ + O(eps^2)
    logical, intent(in) :: derived
    integer, parameter :: n=nt,nh=2*nt,ns=5
    complex(DP) :: vr(ng,n),va(ng,n),Vt(ng,nh),st(nh),d(ng),zz,acc
    complex(DP) :: XR(n,n),XC(n,n),XA(n,n),WR(n,n),WC(n,n),WA(n,n),Rb(n,n),Ab(n,n),Cb(n,n)
    complex(DP) :: M(nh,nh),Wf(nh,nh),W0(nh,nh),Koff(nh,nh),Ed(nh),Wd(nh),Kref(nh,nh)
    complex(DP) :: chi0(ng,ng),p0(ng,ng),dp1(ng,ng),c0d(ns,ns),t2(ns,ns),ci0(ns,ns),p0r(ns,ns),dpr(ns,ns)
    complex(DP) :: fd(ns,ns),fmr(ns,ns),fnq(ns,ns),fmd(ns,ns),Pq(ns,ns),fex(ns,ns),Pex(ns,ns),chib(ng,ng)
    real(DP) :: Et(nh),fr(n),fa(n),Er(n),Ea(n),c_fac,dev,errs(2),eps,fn1,rc(2)
    logical :: xg(ng)
    integer :: idx(ns),i,j,a,b,ig,jg,ie,info
    character(10) :: rows
    rows='explicit'
    if (derived) rows='derived'
    c_fac=0.37_DP
    idx=[1,2,3,4,5]
    xg=.FALSE.
    xg(2:5)=.TRUE.
    d=[(40._DP,0._DP),(1.1_DP,0._DP),(1.1_DP,0._DP),(0._DP,0.8_DP),(0._DP,0.8_DP),(0.6_DP,0._DP),(0.6_DP,0._DP)]
    call random_vertices(vr)
    call random_vertices(va)
    do i=1,n
      fr(i)=0.6_DP+0.05_DP*i
      Er(i)=0.8_DP+0.35_DP*i
      if (derived) then
        do ig=1,ng
          va(ig,i)=conjg(vr(minus(ig),i))
        enddo
        fa(i)=-fr(i)
        Ea(i)=-Er(i)
      else
        fa(i)=-(0.5_DP+0.07_DP*i)
        Ea(i)=-(0.9_DP+0.3_DP*i)
      endif
    enddo
    Vt(:,:n)=vr
    Vt(:,n+1:)=va
    st(:n)=sqrt(fr)
    st(n+1:)=ci*sqrt(-fa)
    Et(:n)=Er
    Et(n+1:)=Ea
    ! exchange blocks: X(A,B) = c s_A s_B sum_{G in xg} conj(v(G,A)) d_G^2 v(G,B); the coupling
    ! block of the matrix is i XC (K_kernel), so XC carries |s| of the anti-resonant row
    do j=1,n
      do i=1,n
        XR(i,j)=c_fac*st(i)*st(j)*sum(conjg(vr(:,i))*d**2*vr(:,j),mask=xg)
        XC(i,j)=c_fac*st(i)*sqrt(-fa(j))*sum(conjg(vr(:,i))*d**2*va(:,j),mask=xg)
        XA(i,j)=c_fac*st(n+i)*st(n+j)*sum(conjg(va(:,i))*d**2*va(:,j),mask=xg)
      enddo
    enddo
    ! W blocks: Hermitian R and A with an attractive diagonal, C symmetric for derived rows
    call random_matrix(WR)
    WR=0.1_DP*(WR+conjg(transpose(WR)))
    call random_matrix(WA)
    WA=0.1_DP*(WA+conjg(transpose(WA)))
    call random_matrix(WC)
    WC=0.1_DP*WC
    if (derived) WC=0.5_DP*(WC+transpose(WC))
    do i=1,n
      WR(i,i)=-0.3_DP-0.02_DP*i
      WA(i,i)=0.25_DP+0.02_DP*i
    enddo
    zz=cmplx(1.6_DP,0.04_DP,kind=DP)
    ! the W part alone, as the matrix holds it (diagonal real(W_ii)), and the full matrix
    call assemble_bse(derived,Et,WR,WA,ci*WC,0._DP,Wf)
    call assemble_bse(derived,Et,XR+WR,XA+WA,ci*(XC+WC),1._DP,M)
    ! 1. the split, both modes
    call TDDFT_Chi_exchange_free_split('nq',M,Vt,st,d,xg,c_fac,Et,Koff,Ed,Wd,info)
    dev=maxval(abs(Koff-Wf))/maxval(abs(Wf))
    do i=1,nh
      dev=max(dev,abs(Wd(i)-Wf(i,i))/maxval(abs(Wf)),abs(Ed(i)-Et(i)))
    enddo
    call check('NQ ('//trim(rows)//' rows): split, Koff = W part, Wd = its diagonal, Ed = E',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    call TDDFT_Chi_exchange_free_split('mdr',M,Vt,st,d,xg,c_fac,Et,Koff,Ed,Wd,info)
    Kref=Wf
    dev=0._DP
    do i=1,nh
      Kref(i,i)=zero
      dev=max(dev,abs(Ed(i)-Et(i)-Wf(i,i)))
    enddo
    dev=max(dev,maxval(abs(Koff-Kref))/maxval(abs(Wf)))
    call check('MDR ('//trim(rows)//' rows): split, Koff = off-diagonal W, Ed = E + Wd',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    ! references on S
    do jg=1,ns
      do ig=1,ns
        acc=zero
        do a=1,nh
          acc=acc+st(a)**2*Vt(idx(ig),a)*conjg(Vt(idx(jg),a))/(zz-Et(a))
        enddo
        c0d(ig,jg)=c_fac*acc
        acc=zero
        do a=1,nh
          do b=1,nh
            acc=acc+st(a)*Vt(idx(ig),a)*Wf(a,b)*st(b)*conjg(Vt(idx(jg),b))/((Et(a)-zz)*(Et(b)-zz))
          enddo
        enddo
        t2(ig,jg)=c_fac*acc
        acc=zero
        do a=1,nh
          acc=acc+st(a)**2*Vt(idx(ig),a)*conjg(Vt(idx(jg),a))/(zz-Et(a)-Wf(a,a))
        enddo
        p0r(ig,jg)=c_fac*acc
        acc=zero
        do a=1,nh
          do b=1,nh
            acc=acc+st(a)*Vt(idx(ig),a)*Kref(a,b)*st(b)*conjg(Vt(idx(jg),b))/((zz-Et(a)-Wf(a,a))*(zz-Et(b)-Wf(b,b)))
          enddo
        enddo
        dpr(ig,jg)=c_fac*acc
      enddo
    enddo
    ci0=c0d
    call inv(ci0)
    fd=matmul(ci0,matmul(t2,ci0))
    fmr=p0r
    call inv(fmr)
    fmr=ci0-fmr+matmul(fmr,matmul(dpr,fmr))
    ! 2. and 3. the kernels of the export routines
    call TDDFT_Chi_full_bubble(zz,Et,Vt,st,c_fac,chi0)
    call nq_export('nq',M,Vt,st,d,xg,c_fac,Et,zz,idx,chi0(idx,idx),fnq,info)
    dev=maxval(abs(fnq-fd))/maxval(abs(fd))
    call check('NQ ('//trim(rows)//' rows): export routines = chi0^-1 T2 chi0^-1 (max rel. dev.)',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    call nq_export('mdr',M,Vt,st,d,xg,c_fac,Et,zz,idx,chi0(idx,idx),fmd,info)
    dev=maxval(abs(fmd-fmr))/maxval(abs(fmr))
    call check('MDR ('//trim(rows)//' rows): export routines = chi0^-1 - p0^-1 + p0^-1 dP1 p0^-1',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    ! the MDR kernel must fail check 2
    dev=maxval(abs(fmd-fd))/maxval(abs(fd))
    if (info==0.and.dev>1.E-3_DP) then
      print '(a,a,a,es9.2)','PASS: NQ (',trim(rows),' rows): MDR kernel (diagonal in the energies) /= chi0^-1 T2 chi0^-1  rel=',dev
    else
      print '(a,a,a,i4,es10.2)','FAIL: NQ (',trim(rows),' rows): the check cannot tell MDR from NQ',info,dev
      failures=failures+1
    endif
    ! Ed = E: the shifted bubble is chi0 and dP1 is T2 (full G set)
    call TDDFT_Chi_mdr_response(zz,cmplx(Et,0._DP,kind=DP),Wf,Vt,st,c_fac,p0,dp1)
    dev=maxval(abs(p0(idx,idx)-c0d))/maxval(abs(c0d))
    dev=max(dev,maxval(abs(dp1(idx,idx)-t2))/maxval(abs(t2)))
    call check('NQ ('//trim(rows)//' rows): Ed = E bubble = chi0 and dP1 = T2 (max rel. dev.)',0,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    ! 4. W without diagonal: the two modes give the same kernel
    do i=1,n
      WR(i,i)=zero
      WA(i,i)=zero
    enddo
    call assemble_bse(derived,Et,XR+WR,XA+WA,ci*(XC+WC),1._DP,W0)
    call nq_export('nq',W0,Vt,st,d,xg,c_fac,Et,zz,idx,chi0(idx,idx),fnq,info)
    call nq_export('mdr',W0,Vt,st,d,xg,c_fac,Et,zz,idx,chi0(idx,idx),fmd,info)
    dev=maxval(abs(fnq-fmd))/maxval(abs(fnq))
    call check('NQ ('//trim(rows)//' rows): W without diagonal, NQ = MDR (max rel. dev.)',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    do i=1,n
      WR(i,i)=-0.3_DP-0.02_DP*i
      WA(i,i)=0.25_DP+0.02_DP*i
    enddo
    ! 5. first order in W: exact kernel(eps W) - fxc_NQ(eps W) = O(eps^2)
    do ie=1,2
      eps=1.E-3_DP*ie
      call assemble_bse(derived,Et,XR+eps*WR,XA+eps*WA,ci*(XC+eps*WC),1._DP,W0)
      call TDDFT_Chi_full_response(zz,W0,Vt,st,c_fac,chib,info)
      call TDDFT_Chi_kernel_from_response(chi0(idx,idx),chib(idx,idx),d(idx),.TRUE.,fex,Pex,rc,info)
      call nq_export('nq',W0,Vt,st,d,xg,c_fac,Et,zz,idx,chi0(idx,idx),fnq,info)
      errs(ie)=maxval(abs(fex-fnq))
      if (ie==1) fn1=maxval(abs(fnq))
    enddo
    if (abs(errs(2)/errs(1)-4._DP)<0.2_DP) then
      print '(a,a,a,es9.2,a,f6.3)','PASS: NQ (',trim(rows),' rows): exact kernel - NQ is second order in W  err(eps)=',&
&           errs(1)/fn1,'  err(2eps)/err(eps)=',errs(2)/errs(1)
    else
      print '(a,a,a,2es10.2)','FAIL: NQ (',trim(rows),' rows): exact kernel - NQ not second order in W ',errs
      failures=failures+1
    endif
  end subroutine

  subroutine nqs_checks(derived)
    ! BSEChiOut= "nqs"/"nqs-res" through TDDFT_Chi_static_nq_kernel, on a coupled BSE matrix
    ! assembled with the rules of K_stored_in_a_big_matrix (derived or explicit anti-resonant
    ! rows), its W part taken by TDDFT_Chi_exchange_free_split ("nq"), as K_Chi_export does.
    ! The kernel must put Kf = c S v^H fxc v S into the Casida matrix. References:
    ! 1. ng >= nh (exact): Kf = W part, rank = nh, resid ~ 0, fxc Hermitian, and the response of
    !    exchange + kernel (TDDFT_Chi_full_dynamic_response) = the BSE response at three z
    ! 2. ng < nh: Kf = S P H P S, H = S^-1 W S^-1, P = v^H (v v^H)^-1 v (built here with an
    !    inverse, not an SVD), resid = ||Kf - W||/||W|| > 0
    ! 3. resonant rows only (TDA): Kf = W_rr and the TDA response of exchange + kernel = the
    !    resonant-block BSE response
    ! 4. error codes: a zero occupation factor (21), wrong sizes (20)
    logical, intent(in) :: derived
    integer, parameter :: n=nt,nh=2*nt,ngx=13,ngs=7
    complex(DP) :: vb(ngx,nh),st(nh),d(ngx),dv(nh),zz(3),r1,r2
    complex(DP) :: XR(n,n),XC(n,n),XA(n,n),WR(n,n),WC(n,n),WA(n,n)
    complex(DP) :: M(nh,nh),Wf(nh,nh),Koff(nh,nh),Ed(nh),Wd(nh),f(ngx,ngx),fs(ngs,ngs),fr(ngx,ngx)
    complex(DP) :: Kf(nh,nh),H(nh,nh),P(nh,nh),vv(ngs,ngs),Kref(nh,nh),F0(ngx,ngx),H0(nh,nh)
    real(DP) :: Et(nh),fo(nh),c_fac,dev,sv(2),resid,rd
    logical :: xg(ngx)
    integer :: i,j,ig,iz,rank,info,mg(ngx)
    character(10) :: rows
    rows='explicit'
    if (derived) rows='derived'
    c_fac=0.37_DP
    ! G list: 0, then pairs (+g,-g); derived anti-resonant vertices v_a(G) = conj(v_r(-G))
    mg(1)=1
    do ig=2,ngx-1,2
      mg(ig)=ig+1
      mg(ig+1)=ig
    enddo
    call random_vertices(vb)
    if (derived) then
      do i=1,n
        do ig=1,ngx
          vb(ig,n+i)=conjg(vb(mg(ig),i))
        enddo
      enddo
    endif
    do i=1,n
      fo(i)=0.6_DP+0.05_DP*i
      Et(i)=0.8_DP+0.35_DP*i
      if (derived) then
        fo(n+i)=-fo(i)
        Et(n+i)=-Et(i)
      else
        fo(n+i)=-(0.5_DP+0.07_DP*i)
        Et(n+i)=-(0.9_DP+0.3_DP*i)
      endif
    enddo
    st(:n)=sqrt(fo(:n))
    st(n+1:)=ci*sqrt(-fo(n+1:))
    ! Coulomb factors even in G (cut Coulomb: one imaginary pair)
    do ig=1,ngx
      d(ig)=cmplx(1._DP/(0.3_DP+0.2_DP*(ig/2)),0._DP,kind=DP)
    enddo
    d(4:5)=cmplx(0._DP,0.7_DP,kind=DP)
    xg=.TRUE.
    xg(1)=.FALSE.
    call random_vertices(Kref(:,1:1))
    dv=Kref(:,1)
    ! exchange and W blocks as in nq_checks
    do j=1,n
      do i=1,n
        XR(i,j)=c_fac*st(i)*st(j)*sum(conjg(vb(:,i))*d**2*vb(:,j),mask=xg)
        XC(i,j)=c_fac*st(i)*sqrt(-fo(n+j))*sum(conjg(vb(:,i))*d**2*vb(:,n+j),mask=xg)
        XA(i,j)=c_fac*st(n+i)*st(n+j)*sum(conjg(vb(:,n+i))*d**2*vb(:,n+j),mask=xg)
      enddo
    enddo
    call random_matrix(WR)
    WR=0.1_DP*(WR+conjg(transpose(WR)))
    call random_matrix(WA)
    WA=0.1_DP*(WA+conjg(transpose(WA)))
    call random_matrix(WC)
    WC=0.1_DP*WC
    if (derived) WC=0.5_DP*(WC+transpose(WC))
    do i=1,n
      WR(i,i)=-0.3_DP-0.02_DP*i
      WA(i,i)=0.25_DP+0.02_DP*i
    enddo
    call assemble_bse(derived,Et,WR,WA,ci*WC,0._DP,Wf)
    call assemble_bse(derived,Et,XR+WR,XA+WA,ci*(XC+WC),1._DP,M)
    call TDDFT_Chi_exchange_free_split('nq',M,vb,st,d,xg,c_fac,Et,Koff,Ed,Wd,info)
    dev=maxval(abs(Koff-Wf))/maxval(abs(Wf))
    call check('NQS ('//trim(rows)//' rows): W part of the BSE matrix from the split',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    ! the TDA export (a resonant BSE run): the split of the resonant block alone is the resonant
    ! block of the coupled split (the exchange of the resonant rows uses only their vertices)
    call TDDFT_Chi_exchange_free_split('nq',M(:n,:n),vb(:,:n),st(:n),d,xg,c_fac,Et(:n),Kref(:n,:n),Ed(:n),Wd(:n),info)
    dev=maxval(abs(Kref(:n,:n)-Koff(:n,:n)))/maxval(abs(Koff(:n,:n)))
    call check('NQS ('//trim(rows)//' rows): split of the resonant block alone = resonant block of the split',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    call TDDFT_Chi_exchange_free_split('nq',M,vb,st,d,xg,c_fac,Et,Koff,Ed,Wd,info)
    ! 1. exact regime
    call TDDFT_Chi_static_nq_kernel(Koff,vb,st,c_fac,1.E-12_DP,f,rank,sv,resid,info)
    Kf=kf_of(f,vb,st)
    dev=maxval(abs(Kf-Koff))/maxval(abs(Koff))
    call check('NQS ('//trim(rows)//' rows, ng >= nh): Casida matrix of the kernel = W part',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    call check('NQS ('//trim(rows)//' rows, ng >= nh): rank = transitions, residual ~ 0',info,&
&              cmplx(real(rank,DP)+resid,0._DP,kind=DP),cmplx(real(nh,DP),0._DP,kind=DP))
    dev=maxval(abs(f-conjg(transpose(f))))/maxval(abs(f))
    call check('NQS ('//trim(rows)//' rows, ng >= nh): static fxc Hermitian',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    zz=[cmplx(0._DP,0._DP,kind=DP),cmplx(1.3_DP,0.03_DP,kind=DP),cmplx(-2.1_DP,0.05_DP,kind=DP)]
    F0=zero
    H0=M-Koff
    do iz=1,3
      call TDDFT_Chi_full_dynamic_response(zz(iz),M,F0,vb,st,c_fac,dv,r1,info)
      call TDDFT_Chi_full_dynamic_response(zz(iz),H0,f,vb,st,c_fac,dv,r2,info)
      call check('NQS ('//trim(rows)//' rows, ng >= nh): exchange + kernel response = BSE response',info,r2,r1)
    enddo
    ! 2. fewer G than transitions: projection, reference with an explicit inverse
    call TDDFT_Chi_static_nq_kernel(Koff,vb(:ngs,:),st,c_fac,1.E-12_DP,fs,rank,sv,resid,info)
    Kf=kf_of(fs,vb(:ngs,:),st)
    vv=matmul(vb(:ngs,:),conjg(transpose(vb(:ngs,:))))
    call inv(vv)
    P=matmul(conjg(transpose(vb(:ngs,:))),matmul(vv,vb(:ngs,:)))
    do j=1,nh
      do i=1,nh
        H(i,j)=Koff(i,j)/(st(i)*st(j))
      enddo
    enddo
    Kref=matmul(P,matmul(H,P))
    do j=1,nh
      do i=1,nh
        Kref(i,j)=st(i)*Kref(i,j)*st(j)
      enddo
    enddo
    dev=maxval(abs(Kf-Kref))/maxval(abs(Kref))
    call check('NQS ('//trim(rows)//' rows, ng < nh): Kf = S P H P S (projection)',info,&
&              cmplx(1._DP+dev,0._DP,kind=DP),(1._DP,0._DP))
    rd=sqrt(sum(abs(Kf-Koff)**2))/sqrt(sum(abs(Koff)**2))
    call check('NQS ('//trim(rows)//' rows, ng < nh): reported residual',info,&
&              cmplx(resid,0._DP,kind=DP),cmplx(rd,0._DP,kind=DP))
    if (rank/=ngs.or.resid<1.E-3_DP) then
      print *,'FAIL: NQS ng < nh: rank should be ng and the residual clearly nonzero',rank,resid
      failures=failures+1
    else
      print '(a,es9.2)',' PASS: NQS ng < nh: rank = ng and nonzero residual',resid
    endif
    ! 3. resonant rows only (TDA)
    call TDDFT_Chi_static_nq_kernel(Koff(:n,:n),vb(:,:n),st(:n),c_fac,1.E-12_DP,fr,rank,sv,resid,info)
    Kf(:n,:n)=kf_of(fr,vb(:,:n),st(:n))
    dev=maxval(abs(Kf(:n,:n)-Koff(:n,:n)))/maxval(abs(Koff(:n,:n)))
    call check('NQS-res ('//trim(rows)//' rows): Casida matrix of the kernel = W_rr, resid ~ 0',info,&
&              cmplx(1._DP+dev+resid,0._DP,kind=DP),(1._DP,0._DP))
    do iz=2,3
      call TDDFT_Chi_full_dynamic_response(zz(iz),M(:n,:n),F0,vb(:,:n),st(:n),c_fac,dv(:n),r1,info)
      call TDDFT_Chi_full_dynamic_response(zz(iz),H0(:n,:n),fr,vb(:,:n),st(:n),c_fac,dv(:n),r2,info)
      call check('NQS-res ('//trim(rows)//' rows): TDA response of exchange + kernel = TDA BSE',info,r2,r1)
    enddo
    ! 4. error codes
    st(3)=zero
    call TDDFT_Chi_static_nq_kernel(Koff,vb,st,c_fac,1.E-12_DP,f,rank,sv,resid,info)
    if (info/=21) then
      print *,'FAIL: NQS zero occupation factor not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: NQS zero occupation factor reported'
    endif
    st(3)=sqrt(fo(3))
    call TDDFT_Chi_static_nq_kernel(Koff,vb,st,c_fac,1.E-12_DP,fs,rank,sv,resid,info)
    if (info/=20) then
      print *,'FAIL: NQS kernel size mismatch not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: NQS kernel size mismatch reported'
    endif
  end subroutine

  subroutine nqsg_checks()
    ! BSEChiOut= "nqsg-res": TDDFT_Chi_perG_inverse and TDDFT_Chi_static_nq_contract. References:
    ! 1. one valence and one conduction band: vp(t,G) = [X(:,:,G)^-1](t,t), each X(:,:,G) inverted
    !    here with zgetri; dev = ||vp v - 1||/sqrt(nh) computed here
    ! 2. X(:,:,G) diagonal (no cross-k pairs): vp = 1/v element by element (reading (a))
    ! 3. two valence and two conduction bands: vp(t,G) = Y(ic(t),iv(t)), Y = X(:,:,G)^-1, for
    !    transitions whose indices are not the diagonal of X
    ! 4. the contraction with this vp: Kf = c S v^H fxc v S = S P^H H P S, P = vp v, H = S^-1 W S^-1
    !    (Kf built with loops, the reference with matmul), and its residual
    ! 5. the contraction with the SVD pseudo-inverse of full-rank v = the "nqs" kernel
    ! 6. error codes: a singular X(:,:,G) (23), an index outside X (20)
    integer, parameter :: nk=4,na=nk,ngx=6,nb=2,nab=2*nb,nh2=nb*nb*nb
    complex(SP) :: X(na,na,ngx),X2(nab,nab,ngx)
    complex(DP) :: XD(na,na),Y(na,na),vp(na,ngx),vref(na,ngx),v(ngx,na),P(na,na),Kw(na,na)
    complex(DP) :: H(na,na),Kf(na,na),Kref(na,na),fx(ngx,ngx),f2(ngx,ngx),st(na)
    complex(DP) :: vp2(nh2,ngx),vr2(nh2,ngx)
    real(DP) :: rcmin,dev,dref,resid,rd,sv(2),c_fac,rc_g(ngx),vp_g(ngx)
    integer :: iv(na),ic(na),iv2(nh2),ic2(nh2),t,ig,i,j,k,a,b,info,rank
    c_fac=0.37_DP
    do t=1,na
      iv(t)=t
      ic(t)=t
      st(t)=cmplx(sqrt(0.7_DP+0.05_DP*t),0._DP,kind=DP)
    enddo
    do ig=1,ngx
      call random_matrix(XD)
      do t=1,na
        XD(t,t)=XD(t,t)+cmplx(1.5_DP,0._DP,kind=DP)
      enddo
      X(:,:,ig)=cmplx(XD,kind=SP)
    enddo
    ! 1.
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info)
    do ig=1,ngx
      Y=cmplx(X(:,:,ig),kind=DP)
      call inv(Y)
      do t=1,na
        vref(t,ig)=Y(t,t)
      enddo
      v(ig,:)=[(cmplx(X(t,t,ig),kind=DP),t=1,na)]
    enddo
    rd=maxval(abs(vp-vref))/maxval(abs(vref))
    call check('NQSG: vp(t,G) = diagonal of the inverse of each X(:,:,G)',info,cmplx(1._DP+rd,0._DP,kind=DP),&
&              (1._DP,0._DP))
    P=matmul(vp,v)
    do t=1,na
      P(t,t)=P(t,t)-(1._DP,0._DP)
    enddo
    dref=sqrt(sum(abs(P)**2)/real(na,DP))
    call check('NQSG: reported ||vp v - 1||/sqrt(nh)',info,cmplx(dev,0._DP,kind=DP),cmplx(dref,0._DP,kind=DP))
    if (dev<1.E-3_DP.or.rcmin<=0._DP.or.rcmin>1._DP) then
      print *,'FAIL: NQSG: with cross-k pairs vp v should differ from 1, and 0 < rcmin <= 1',dev,rcmin
      failures=failures+1
    else
      print '(a,2es10.2)',' PASS: NQSG: vp v /= 1 with cross-k pairs; rcmin in (0,1]',dev,rcmin
    endif
    ! 2.
    Y=X(:,:,1)
    do ig=1,ngx
      do j=1,na
        do i=1,na
          if (i/=j) X(i,j,ig)=(0._SP,0._SP)
        enddo
      enddo
    enddo
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info)
    do ig=1,ngx
      do t=1,na
        vref(t,ig)=1._DP/cmplx(X(t,t,ig),kind=DP)
      enddo
    enddo
    rd=maxval(abs(vp-vref))/maxval(abs(vref))
    call check('NQSG: diagonal X(:,:,G) (no cross-k pairs): vp = 1/v element by element',info,&
&              cmplx(1._DP+rd,0._DP,kind=DP),(1._DP,0._DP))
    ! reading (a) directly ("nqsa-res"), the per-G diagnostics of a diagonal X (rcond = min/max
    ! |diagonal| in the 1-norm, |vp v| = 1)
    do ig=1,ngx
      v(ig,:)=[(cmplx(X(t,t,ig),kind=DP),t=1,na)]
    enddo
    call TDDFT_Chi_elementwise_inverse(v,vr2(:na,:),dref,info)
    rd=maxval(abs(vr2(:na,:)-vp))/maxval(abs(vp))
    call check('NQSA: element-wise inverse = per-G inverse of a diagonal X',info,cmplx(1._DP+rd,0._DP,kind=DP),&
&              (1._DP,0._DP))
    call check('NQSA: min/max |v|',info,cmplx(dref,0._DP,kind=DP),&
&              cmplx(minval(abs(v))/maxval(abs(v)),0._DP,kind=DP))
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info,rc_g,vp_g)
    rd=0._DP
    do ig=1,ngx
      rd=max(rd,abs(rc_g(ig)-minval(abs(v(ig,:)))/maxval(abs(v(ig,:)))),abs(vp_g(ig)-1._DP))
    enddo
    call check('NQSG: per-G rcond and max |vp v| of a diagonal X',info,cmplx(1._DP+rd,0._DP,kind=DP),&
&              (1._DP,0._DP))
    if (abs(rcmin-minval(rc_g))>0._DP) then
      print *,'FAIL: NQSG rcmin is not the minimum of the per-G rcond',rcmin,minval(rc_g)
      failures=failures+1
    else
      print *,'PASS: NQSG rcmin = minimum of the per-G rcond'
    endif
    v(2,3)=zero
    call TDDFT_Chi_elementwise_inverse(v,vr2(:na,:),dref,info)
    if (info/=24) then
      print *,'FAIL: NQSA zero vertex not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: NQSA zero vertex reported'
    endif
    ! 3. states i = (k, band): valence (k,1..nb) and conduction (k,1..nb); t = (k, v, c)
    do ig=1,ngx
      call random_matrix(Y)
      do i=1,nab
        Y(i,i)=Y(i,i)+cmplx(2._DP,0._DP,kind=DP)
      enddo
      X2(:,:,ig)=cmplx(Y,kind=SP)
    enddo
    t=0
    do k=1,2
      do a=1,nb
        do b=1,nb
          t=t+1
          iv2(t)=(k-1)*nb+a
          ic2(t)=(k-1)*nb+b
        enddo
      enddo
    enddo
    call TDDFT_Chi_perG_inverse(X2,iv2,ic2,vp2,rcmin,dev,info)
    do ig=1,ngx
      Y=cmplx(X2(:,:,ig),kind=DP)
      call inv(Y)
      do t=1,nh2
        vr2(t,ig)=Y(ic2(t),iv2(t))
      enddo
    enddo
    rd=maxval(abs(vp2-vr2))/maxval(abs(vr2))
    call check('NQSG: two bands each: vp(t,G) = Y(ic(t),iv(t))',info,cmplx(1._DP+rd,0._DP,kind=DP),&
&              (1._DP,0._DP))
    ! 4. the contraction, on the cross-pair vp of 1.
    do ig=1,ngx
      call random_matrix(XD)
      do t=1,na
        XD(t,t)=XD(t,t)+cmplx(1.5_DP,0._DP,kind=DP)
      enddo
      X(:,:,ig)=cmplx(XD,kind=SP)
      v(ig,:)=[(cmplx(X(t,t,ig),kind=DP),t=1,na)]
    enddo
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info)
    call random_matrix(Kw)
    Kw=0.1_DP*(Kw+conjg(transpose(Kw)))
    call TDDFT_Chi_static_nq_contract(Kw,v,vp,st,c_fac,fx,resid,info)
    Kf=kf_of(fx,v,st)
    P=matmul(vp,v)
    do j=1,na
      do i=1,na
        H(i,j)=Kw(i,j)/(st(i)*st(j))
      enddo
    enddo
    Kref=matmul(conjg(transpose(P)),matmul(H,P))
    do j=1,na
      do i=1,na
        Kref(i,j)=st(i)*Kref(i,j)*st(j)
      enddo
    enddo
    rd=maxval(abs(Kf-Kref))/maxval(abs(Kref))
    call check('NQSG: contraction: Kf = S P^H H P S, P = vp v',info,cmplx(1._DP+rd,0._DP,kind=DP),(1._DP,0._DP))
    rd=sqrt(sum(abs(Kf-Kw)**2))/sqrt(sum(abs(Kw)**2))
    call check('NQSG: contraction: reported residual',info,cmplx(resid,0._DP,kind=DP),cmplx(rd,0._DP,kind=DP))
    rd=maxval(abs(fx-conjg(transpose(fx))))/maxval(abs(fx))
    call check('NQSG: static fxc Hermitian',info,cmplx(1._DP+rd,0._DP,kind=DP),(1._DP,0._DP))
    ! 5. the contraction with the pseudo-inverse of a full-rank v is the "nqs" kernel
    call TDDFT_Chi_static_nq_kernel(Kw,v,st,c_fac,1.E-12_DP,f2,rank,sv,resid,info)
    Y=matmul(conjg(transpose(v)),v)
    call inv(Y)
    vp=matmul(Y,conjg(transpose(v)))
    call TDDFT_Chi_static_nq_contract(Kw,v,vp,st,c_fac,fx,rd,info)
    rd=maxval(abs(fx-f2))/maxval(abs(f2))
    call check('NQSG: contraction with (v^H v)^-1 v^H = the "nqs" kernel (full rank)',info,&
&              cmplx(1._DP+rd+resid,0._DP,kind=DP),(1._DP,0._DP))
    ! 6.
    X(:,:,3)=(0._SP,0._SP)
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info)
    if (info/=23) then
      print *,'FAIL: NQSG singular pair matrix not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: NQSG singular pair matrix reported'
    endif
    ic(2)=na+1
    call TDDFT_Chi_perG_inverse(X,iv,ic,vp,rcmin,dev,info)
    if (info/=20) then
      print *,'FAIL: NQSG index outside the pair matrix not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: NQSG index outside the pair matrix reported'
    endif
  end subroutine

  function kf_of(fk,vk,sk) result(K)
    ! Kf(A,B) = c s_A s_B sum_GG' conj(v(G,A)) fxc(G,G') v(G',B), written out as loops
    complex(DP), intent(in) :: fk(:,:),vk(:,:),sk(:)
    complex(DP) :: K(size(sk),size(sk)),acc
    integer :: a,b,g1,g2
    do b=1,size(sk)
      do a=1,size(sk)
        acc=zero
        do g2=1,size(vk,1)
          do g1=1,size(vk,1)
            acc=acc+conjg(vk(g1,a))*fk(g1,g2)*vk(g2,b)
          enddo
        enddo
        K(a,b)=0.37_DP*sk(a)*sk(b)*acc
      enddo
    enddo
  end function

  subroutine nq_export(mode,Mx,Vt,st,d,xg,c_fac,Et,zz,idx,chi0s,fk,info)
    ! what K_Chi_export does for "nq"/"mdr": the split, then the first-order kernel on idx at zz
    character(*), intent(in) :: mode
    complex(DP), intent(in) :: Mx(:,:),Vt(:,:),st(:),d(:),zz,chi0s(:,:)
    logical, intent(in) :: xg(:)
    real(DP), intent(in) :: c_fac,Et(:)
    integer, intent(in) :: idx(:)
    complex(DP), intent(out) :: fk(:,:)
    integer, intent(out) :: info
    complex(DP) :: Koff(size(st),size(st)),Ed(size(st)),Wd(size(st)),Pq(size(idx),size(idx))
    real(DP) :: rc(2)
    call TDDFT_Chi_exchange_free_split(mode,Mx,Vt,st,d,xg,c_fac,Et,Koff,Ed,Wd,info)
    if (info/=0) return
    call TDDFT_Chi_first_order_kernel(mode,zz,Ed,Koff,Vt,st,c_fac,idx,chi0s,d(idx),fk,Pq,rc,info)
  end subroutine

  subroutine assemble_bse(derived,Et,R,A,C,efac,Mx)
    ! K_stored_in_a_big_matrix for one "R" block, one "C" block and (explicit rows) one "A"
    ! block at the origin: upper triangles, energies on the diagonal as real(K_ii) + E
    logical, intent(in) :: derived
    real(DP), intent(in) :: Et(2*nt),efac
    complex(DP), intent(in) :: R(nt,nt),A(nt,nt),C(nt,nt)
    complex(DP), intent(out) :: Mx(2*nt,2*nt)
    complex(DP) :: mij
    integer :: ir,ic,n
    n=nt
    Mx=zero
    do ic=1,n
      do ir=1,ic
        mij=R(ir,ic)
        if (ir==ic) mij=real(mij)+efac*Et(ir)
        Mx(ir,ic)=mij
        Mx(ic,ir)=conjg(mij)
        if (derived) then
          Mx(ir+n,ic+n)=-conjg(mij)
          Mx(ic+n,ir+n)=-mij
        else
          mij=A(ir,ic)
          if (ir==ic) mij=real(mij)+efac*Et(n+ir)
          Mx(ir+n,ic+n)=mij
          Mx(ic+n,ir+n)=conjg(mij)
        endif
      enddo
    enddo
    do ic=1,n
      do ir=1,n
        if (derived.and.ir>ic) cycle
        mij=C(ir,ic)
        Mx(ir,ic+n)=mij
        Mx(ic+n,ir)=-conjg(mij)
        if (derived) then
          Mx(ic,ir+n)=mij
          Mx(ir+n,ic)=-conjg(mij)
        endif
      enddo
    enddo
  end subroutine

  function diag(x) result(m)
    real(DP), intent(in) :: x(:)
    complex(DP) :: m(size(x),size(x))
    integer :: i
    m=zero
    do i=1,size(x)
      m(i,i)=x(i)
    enddo
  end function

  subroutine inv(mat)
    complex(DP), intent(inout) :: mat(:,:)
    complex(DP) :: lw(4*size(mat,1))
    integer :: ip(size(mat,1)),info,n
    n=size(mat,1)
    call zgetrf(n,n,mat,n,ip,info)
    call zgetri(n,mat,n,ip,lw,size(lw),info)
  end subroutine

  subroutine spectral_checks()
    ! BSEChiSolver= "diago": TDDFT_Chi_spectral_setup/_response against TDDFT_Chi_full_response
    ! (the "solve" route), G-resolved, on
    !  1. a coupled BSE matrix in yambo's storage, anti-resonant rows derived from the resonant
    !     ones: [[R, i B], [i B*, -R*]] with R Hermitian, B symmetric, s = (s, i s), stable
    !     (real +-E pairs), at z = 0 and on the real axis with a broadening;
    !  2. a general non-Hermitian matrix with complex eigenvalues (explicit rows, f < 0);
    !  3. error codes: sizes, z on an eigenvalue;
    !  4. a control that must fail: the "diago" response of a matrix compared with the "solve"
    !     response of the same matrix with the coupling block's i dropped.
    integer, parameter :: nh=2*nt
    complex(DP) :: M(nh,nh),Rb(nt,nt),Bb(nt,nt),V(ng,nh),sf(nh),Ex(nh),Pv(ng,nh),Qv(nh,ng)
    complex(DP) :: chib(ng,ng),chis(ng,ng),zz,zs(4),Pbad(ng,nh+1)
    real(DP) :: E(nt),fo(nh),c_fac,rcR,worst,worst_im
    integer :: t,i,iz,info
    c_fac=0.37_DP
    zs=[(0._DP,0._DP),cmplx(0.9_DP,0.02_DP,kind=DP),cmplx(1.6_DP,0.05_DP,kind=DP),cmplx(-1.2_DP,0.01_DP,kind=DP)]
    ! 1. derived rows, yambo storage
    call random_vertices(V)
    call random_matrix(Rb)
    Rb=0.1_DP*(Rb+conjg(transpose(Rb)))
    call random_matrix(Bb)
    Bb=0.1_DP*(Bb+transpose(Bb))
    do t=1,nt
      E(t)=0.8_DP+0.35_DP*t
      Rb(t,t)=Rb(t,t)+E(t)
      sf(t)=sqrt(0.6_DP+0.2_DP*t)
      sf(nt+t)=ci*sf(t)
    enddo
    M(:nt,:nt)=Rb
    M(:nt,nt+1:)=ci*Bb
    M(nt+1:,:nt)=-conjg(ci*Bb)
    M(nt+1:,nt+1:)=-conjg(Rb)
    call TDDFT_Chi_spectral_setup(M,V,sf,Ex,Pv,Qv,rcR,info)
    worst_im=maxval(abs(aimag(Ex)))/maxval(abs(Ex))
    if (info/=0.or.worst_im>1.E-12_DP.or.count(real(Ex)>0._DP)/=nt) then
      print *,'FAIL: spectral setup on a stable coupled matrix: ierr, max|Im E|/max|E|, E>0 count',&
&             info,worst_im,count(real(Ex)>0._DP)
      failures=failures+1
    else
      print '(a,es9.2,a,es9.2)','PASS: spectral setup on a stable coupled matrix: real +-E pairs, max|Im E|/|E|=',&
&             worst_im,'  rcond(R)=',rcR
    endif
    worst=0._DP
    do iz=1,size(zs)
      call TDDFT_Chi_full_response(zs(iz),M,V,sf,c_fac,chib,info)
      call TDDFT_Chi_spectral_response(zs(iz),Ex,Pv,Qv,c_fac,chis,i)
      if (info/=0.or.i/=0) worst=huge(1._DP)
      worst=max(worst,maxval(abs(chis-chib))/maxval(abs(chib)))
    enddo
    call check('diago = solve, derived rows, z=0 and real axis (max rel. dev.)',0,&
&              cmplx(1._DP+worst,0._DP,kind=DP),(1._DP,0._DP))
    ! 2. general non-Hermitian matrix, explicit rows with negative occupations
    call random_vertices(V)
    call random_matrix(M)
    M=0.3_DP*M
    do t=1,nt
      fo(t)=0.6_DP+0.2_DP*t
      fo(nt+t)=-(0.5_DP+0.3_DP*t)
      M(t,t)=M(t,t)+0.8_DP+0.35_DP*t
      M(nt+t,nt+t)=M(nt+t,nt+t)-(0.9_DP+0.3_DP*t)
    enddo
    do i=1,nh
      sf(i)=sqrt(cmplx(fo(i),kind=DP))
    enddo
    call TDDFT_Chi_spectral_setup(M,V,sf,Ex,Pv,Qv,rcR,info)
    worst=0._DP
    do iz=1,size(zs)
      call TDDFT_Chi_full_response(zs(iz),M,V,sf,c_fac,chib,info)
      call TDDFT_Chi_spectral_response(zs(iz),Ex,Pv,Qv,c_fac,chis,i)
      if (info/=0.or.i/=0) worst=huge(1._DP)
      worst=max(worst,maxval(abs(chis-chib))/maxval(abs(chib)))
    enddo
    print '(a,es9.2)','      general matrix: max |Im E| =',maxval(abs(aimag(Ex)))
    call check('diago = solve, non-Hermitian matrix, complex eigenvalues (max rel. dev.)',0,&
&              cmplx(1._DP+worst,0._DP,kind=DP),(1._DP,0._DP))
    ! 3. error codes
    call TDDFT_Chi_spectral_setup(M(:nh-1,:nh-1),V,sf,Ex,Pv,Qv,rcR,info)
    if (info/=20) then
      print *,'FAIL: spectral setup size mismatch not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: spectral setup size mismatch reported'
    endif
    call TDDFT_Chi_spectral_setup(M,V,sf,Ex,Pv,Qv,rcR,info)
    call TDDFT_Chi_spectral_response(zs(2),Ex,Pbad,Qv,c_fac,chis,info)
    if (info/=20) then
      print *,'FAIL: spectral response size mismatch not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: spectral response size mismatch reported'
    endif
    zz=Ex(3)
    call TDDFT_Chi_spectral_response(zz,Ex,Pv,Qv,c_fac,chis,info)
    if (info/=30) then
      print *,'FAIL: z on an eigenvalue not reported, ierr=',info
      failures=failures+1
    else
      print *,'PASS: z on an eigenvalue reported'
    endif
    ! 4. control: dropping the i of the coupling block must be detected
    M(:nt,:nt)=Rb
    M(:nt,nt+1:)=ci*Bb
    M(nt+1:,:nt)=-conjg(ci*Bb)
    M(nt+1:,nt+1:)=-conjg(Rb)
    do t=1,nt
      sf(t)=sqrt(0.6_DP+0.2_DP*t)
      sf(nt+t)=ci*sf(t)
    enddo
    call TDDFT_Chi_spectral_setup(M,V,sf,Ex,Pv,Qv,rcR,info)
    M(:nt,nt+1:)=Bb
    M(nt+1:,:nt)=-conjg(Bb)
    call TDDFT_Chi_full_response(zs(3),M,V,sf,c_fac,chib,info)
    call TDDFT_Chi_spectral_response(zs(3),Ex,Pv,Qv,c_fac,chis,i)
    worst=maxval(abs(chis-chib))/maxval(abs(chib))
    if (worst<1.E-6_DP) then
      print '(a,es9.2)','FAIL: control (coupling block without i) not detected, rel. dev. ',worst
      failures=failures+1
    else
      print '(a,es9.2)','PASS: control (coupling block without i) detected, rel. dev. ',worst
    endif
  end subroutine

  subroutine check(what,err,got,expected)
    character(*), intent(in) :: what
    integer,      intent(in) :: err
    complex(DP),  intent(in) :: got,expected
    real(DP) :: rel
    rel=abs(got-expected)/max(abs(expected),1.E-30_DP)
    if (err/=0.or.rel>1.E-10_DP) then
      print '(a,a,i4,a,es10.2,a,2es14.6,a,2es14.6)','FAIL: ',what,err,' rel=',rel,' got=',got,' ref=',expected
      failures=failures+1
    else
      print '(a,a,a,es9.2)','PASS: ',what,'  rel=',rel
    endif
  end subroutine

end program test_chi_dynamic
