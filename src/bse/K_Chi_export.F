!
! License-Identifier: GPL
!
! Copyright (C) 2026 Adolfo Partida
!
! Authors: Adolfo Partida, with AI assistance (Claude Code)
!
subroutine K_Chi_export(iq,Ken,Xk,W)
 !
 ! BSEChiOut: the xc kernel that reproduces this BSE, written as an ndb.Chi.
 !
 ! The coupled BSE matrix M (its transition energies, the exchange vbar and, with
 ! BSKmod= "SEX", the screened e-h attraction W) gives the G-resolved response
 !
 !   chib(G,G';z) = c B_G^T [z - M]^-1 A_G'              (TDDFT_Chi_pair_response)
 !
 ! on the Chi vertices that K_kernel collected. With P^-1 = chib^-1 + vbar the kernel
 !
 !   "exc" : fxc = Pqp^-1 - P^-1,  Pqp = bubble of the BSE transition energies
 !   "full": fxc = chi0^-1 - P^-1, chi0 = bubble of the KS transition energies
 !   "mdr" : as "exc", with P from the exchange-free BSE matrix to first order in its
 !           off-diagonal part (Marini-Del Sole-Rubio, TDDFT_Chi_mdr_response; their
 !           diagonal is one shift per q, here each transition's own W_tt): an
 !           approximate BSE-derived kernel, not the one that reproduces this BSE
 !   "nq"  : as "exc", fxc = Pqp^-1 T2 Pqp^-1 with the whole W part of the exchange-free
 !           matrix, diagonal included, to first order: the "mdr" route with Ed = E, whose
 !           shifted bubble is then Pqp itself. Sottile-Olevano-Reining, PRL 91, 056402,
 !           Eq. 3 (resonant part), and Adragna-Del Sole-Marini, PRB 68, 165108, Eqs. 9 and 11
 !           (with the anti-resonant and coupling terms); doc/greens_function_fxc.md
 !   "nqs", "nqs-res": static fxc whose Casida matrix is the W part of the BSE (coupling, or the
 !           resonant block), with the inverse of the pair functions in (transition, G) (SVD)
 !   "nqsg-res": the same contraction with the inverse taken at each G of the square matrix of
 !           all (v k1, c k2) pairs (K_Chi_cross_pairs, TDDFT_Chi_perG_inverse): the UCF slides
 !           read literally; resonant only, q = 0, as many valence as conduction states
 !   "nqsa-res": the same contraction with the inverse element by element, 1/v(G,t) (reading (a);
 !           what the per-G inverse gives when the cross-k pairs vanish); resonant only, q = 0
 !
 ! makes the Casida response with the same reference energies and vbar equal to chib,
 ! and so reproduces this BSE, exciton included (tests/chi_dynamic). ndb.Chi stores
 ! chi0/Pqp as "chi0", P and fxc. Its first frequency is z = 0 exactly (static Casida),
 ! followed by the BSE frequencies (BSEChiDyn with the same BSE grid).
 !
 ! Any BSE momentum q (BSEQptR): at finite q the transitions are v(k-q) -> c(k) and
 ! the vertices rho(q+G) come from the wavefunctions (no dipoles). The anti-resonant
 ! transitions are then explicit (K_driver_init), each with its own vertex, energy and
 ! occupation, and the response runs over all rows of BS_mat (TDDFT_Chi_full_*); at
 ! q=0 they are derived from the resonant ones, a special case of the same formulas.
 ! The exchange drops G=0 (Lkind="bar", the default: vbar) or keeps it (Lkind="full",
 ! or "default" with a Coulomb cutoff at q>1), and P^-1 = chib^-1 + vbar or chib^-1 + v
 ! accordingly. The header of ndb.Chi is written once per run; each q adds its fragment.
 !
 ! BSEChiSolver= "diago" computes chib from one diagonalization of M (TDDFT_Chi_spectral_setup)
 ! instead of one linear solve per frequency ("solve", the default). It is checked against the
 ! solve at z=0 and in the middle of the grid; if the setup fails or the two differ by more than
 ! diago_tol, the solve is used. The rest (bubble, kernel, checks, I/O) is the same.
 !
 use pars,           ONLY:SP,DP,pi,schlen,lchlen,cZERO
 use units,          ONLY:HA2EV
 use frequency,      ONLY:w_samp,W_reset,W_duplicate
 use electrons,      ONLY:levels,n_spinor,n_sp_pol
 use D_lattice,      ONLY:Tel
 use R_lattice,      ONLY:bz_samp,bare_qpg,qindx_X,g_vec
 use com,            ONLY:msg,isec
 use stderr,         ONLY:intc,real2ch,STRING_match
 use parallel_m,     ONLY:ncpu
 use X_m,            ONLY:X_t,X_reset,global_gauge
 use BS,             ONLY:BS_K_coupling,BS_K_dim,BS_H_dim,BS_res_ares_n_mat,BS_n_g_fxc,BS_bands,BS_K_Chi_out,&
&                         BSE_L_kind,l_BS_ares_from_res,BS_G_inplane,BS_K_Chi_solver
 use BS_solvers,     ONLY:BS_mat,BSS_eh_E,BSS_eh_W,BSS_eh_Z,BSS_eh_table,BSS_q0,BSS_dipoles_opt,BSS_eh_f
 use Chi_m,          ONLY:Chi_ng,Chi_n_freqs,Chi_alloc,Chi_free,Chi_freqs,Chi_0,Chi_P,Chi_fxc,Chi_rcond,&
&                         Chi_QP_applied,Chi_QP_action,Chi_convention,Chi_G_mode,Chi_G_axis,Chi_G_db,&
&                         Chi_optical_q0,Chi_optical_q0_known,Chi_G0_error,Chi_rcond_floor,&
&                         Chi_dyn_V,Chi_dyn_filled,Chi_dyn_c,Chi_dyn_free
 use Chi_m,          ONLY:Chi_occupations,Chi_occ_bands,Chi_occ_nk,Chi_occ_nsp,Chi_occ_nbf,Chi_occ_nbm,&
&                         Chi_occ_Tel,Chi_occ_alloc,Chi_occ_free,Chi_occ_E,Chi_n_trans,Chi_serial
 use IO_int,         ONLY:io_control
 use IO_m,           ONLY:OP_WR_CL,OP_APP_CL,REP
 use TDDFT_Chi_dynamic_m, ONLY:TDDFT_Chi_full_response,TDDFT_Chi_full_bubble,TDDFT_Chi_kernel_from_response,&
&                              TDDFT_Chi_full_dynamic_response,TDDFT_Chi_mdr_response,&
&                              TDDFT_Chi_exchange_free_split,TDDFT_Chi_first_order_kernel,&
&                              TDDFT_Chi_spectral_setup,TDDFT_Chi_spectral_response,&
&                              TDDFT_Chi_static_nq_kernel,TDDFT_Chi_static_nq_contract,TDDFT_Chi_perG_inverse,&
&                              TDDFT_Chi_elementwise_inverse
 use timing_m,       ONLY:timing
 !
 implicit none
 !
 integer       :: iq
 type(levels)  :: Ken
 type(bz_samp) :: Xk
 type(w_samp)  :: W
 !
 ! Work Space
 !
 character(1)             :: sec
 logical                  :: l_exc,l_qp,l_full_L,l_mdr,l_nq,l_chi_ok,l_diago,l_nqs,l_nqs_res,l_nqsg,l_nqsa
 ! static kernels: exported from a resonant (TDA) BSE (l_tda), at z = 0 only, checked at one probe
 ! frequency zc(1) (the other modes: at nine frequencies of the BSE grid)
 logical                  :: l_tda
 integer                  :: iu
 character(lchlen)        :: dump_name
 integer                  :: nchk
 complex(DP)              :: zc(9),hc(9)
 character(3)             :: lab
 ! "nqs"/"nqs-res": the static kernel on S (fq), the matrix E + Kf of its response (Mq),
 ! rows used (nr: all, or the resonant ones), rank, singular values and residual of the SVD
 complex(DP), allocatable :: fq(:,:),Mq(:,:),Tq(:,:)
 integer                  :: nr,nqs_rank
 real(DP)                 :: nqs_sv(2),nqs_resid,nqs_err,nqs_nrm
 real(DP),    parameter   :: nqs_tol=1.E-6_DP
 ! "nqsg-res": valence and conduction states (BZ k, band), the state of each transition, the
 ! per-G pair matrices X, the per-G "inverse" vpg, its smallest rcond and |vpg v - 1|
 integer,     allocatable :: kv(:),bv(:),kc(:),bc(:),iv(:),ic(:),map_v(:,:),map_c(:,:)
 complex(SP), allocatable :: Xpair(:,:,:)
 complex(DP), allocatable :: vpg(:,:)
 integer                  :: na,na_c
 real(DP)                 :: nqsg_rc,nqsg_dev,nqsg_diag,nqsg_nrm,rc_g0
 ! per-G diagnostics of "nqsg-res": rcond and max |vp v| of each G, the G sorted by rcond
 real(DP),    allocatable :: rc_g(:),vp_g(:)
 integer                  :: ng_bad(3),i_worst(5),iw5
 complex(DP), allocatable :: Pd(:,:)
 logical, save            :: header_done=.FALSE.
 integer                  :: n,nh,ng,nw,iw,it,ig,jg,ik,ikv,ierr,n_bad,ID,io_err
 integer,     external    :: io_Chi
 integer,     allocatable :: err_w(:)
 real(DP)                 :: herm,scale_max,rc(2),rp
 real(SP),    allocatable :: rcp_w(:)
 real(SP)                 :: w_pole(6),w_zero(6),a_max,p_max,y0,y1,y2
 integer                  :: n_pole,n_zero,dt(8)
 character(schlen)        :: rc_lab
 real(DP),    allocatable :: E_ref(:)
 complex(DP), allocatable :: d(:),H0(:,:),zz(:),chib(:,:),chi0(:,:),f(:,:),Pm(:,:)
 complex(DP), allocatable :: head(:),F0(:,:),chs(:,:),c0s(:,:),fs(:,:),Ps(:,:)
 complex(DP), allocatable :: Vf(:,:),sf(:),df(:)
 complex(DP), allocatable :: Hw(:,:),Ed(:),Wd(:),Kd(:),p0(:,:),dpm(:,:),p0s(:,:)
 logical,     allocatable :: xg(:)
 real(DP)                 :: mdr_err,mdr_nrm
 integer,     allocatable :: S(:)
 integer                  :: ns
 complex(DP)              :: rr(9),lam
 real(DP)                 :: head_err
 integer                  :: is,iws(9),ipass,iw_range(2)
 complex(DP), allocatable :: Ex(:),Pv(:,:),Qv(:,:)
 real(DP)                 :: rc_R,diago_err
 real(DP),    parameter   :: diago_tol=1.E-8_DP
 type(X_t)                :: X_io
 type(w_samp)             :: W_io
 !
 call timing('ChiExport',OPR='start')
 !
 if (isec(2)/=0) sec="="
 if (isec(2)==0) sec="+"
 call section(sec,'Chi kernel from the BSE @q'//trim(intc(iq)))
 !
 l_mdr=trim(BS_K_Chi_out)=='mdr'
 l_nq =trim(BS_K_Chi_out)=='nq'
 l_nqsg=trim(BS_K_Chi_out)=='nqsg-res'
 l_nqsa=trim(BS_K_Chi_out)=='nqsa-res'
 l_nqs_res=trim(BS_K_Chi_out)=='nqs-res'.or.l_nqsg.or.l_nqsa
 l_nqs=trim(BS_K_Chi_out)=='nqs'.or.l_nqs_res
 l_exc=trim(BS_K_Chi_out)=='exc'.or.l_mdr.or.l_nq.or.l_nqs
 lab='MDR'
 if (l_nq) lab='NQ'
 if (l_nqs) lab='NQS'
 if ((l_nqsg.or.l_nqsa).and.iq/=1) call error('[Chi/BSK] BSEChiOut= "'//trim(BS_K_Chi_out)//&
&  '": optical q (BSEQptR 1 | 1) only')
 !
 if (.not.l_BS_ares_from_res.and.iq==1) &
&  call error('[Chi/BSK] BSEChiOut at the optical q: anti-resonant blocks from the resonant ones only (no ImposeAsym)')
 if (ncpu/=1) call error('[Chi/BSK] BSEChiOut is serial (MPI); use OpenMP threads')
 ! the static TDA kernels need only the resonant W block: a resonant BSE run is enough
 l_tda=.not.BS_K_coupling
 if (l_tda.and..not.l_nqs_res) call error('[Chi/BSK] BSEChiOut needs BSEmod= "coupling"')
 if (l_tda) call msg('r','[Chi/BSK] TDA export: kernel from the resonant BSE (no de-excitation rows)')
 if (BS_res_ares_n_mat/=1) call error('[Chi/BSK] BSEChiOut: one BSE matrix only (found '//&
&  trim(intc(BS_res_ares_n_mat))//'. With BSEmod= "coupling" it is 1: an object file older than the modules '//&
&  'reads another variable; rebuild after make clean what=dep and make clean)')
 if (trim(global_gauge)/='length') call error('[Chi/BSK] BSEChiOut: length gauge only')
 if (.not.allocated(Chi_dyn_V)) call error('[Chi/BSK] BSEChiOut: no Chi vertices (the kernel must be built in this run)')
 if (.not.all(Chi_dyn_filled(:,1)).or.(.not.l_tda.and..not.all(Chi_dyn_filled))) &
&  call error('[Chi/BSK] BSEChiOut: some transitions have no Chi vertex')
 !
 call K_components_folded_in_serial_arrays(iq)
 if (allocated(BSS_eh_W).or.allocated(BSS_eh_Z)) &
&  call error('[Chi/BSK] BSEChiOut: transition widths/Z factors are not supported')
 call K_stored_in_a_big_matrix(1,iq,"DIAGO")
 !
 n =BS_K_dim(1)
 nh=BS_H_dim
 ng=BS_n_g_fxc
 if (size(BS_mat,1)/=nh.or.size(Chi_dyn_V,1)/=ng.or.(nh/=2*n.and..not.(l_tda.and.nh==n))) &
&  call error('[Chi/BSK] BSEChiOut: inconsistent dimensions')
 !
 ! Reference transition energies of the bubble the kernel is measured from
 !
 ! Every row A of BS_mat: vertex, s_A = sqrt(f_A) (i sqrt|f_A| for the anti-resonant
 ! rows, as in K_kernel), oscillator and reference energy
 allocate(E_ref(nh),d(ng),Vf(ng,nh),sf(nh),df(nh))
 Vf(:,:n)=Chi_dyn_V(:,:,1)
 if (nh==2*n) Vf(:,n+1:)=Chi_dyn_V(:,:,2)
 do it=1,nh
   sf(it)=sqrt(cmplx(BSS_eh_f(it),kind=DP))
   df(it)=cmplx(BSS_dipoles_opt(1,it),kind=DP)
 enddo
 l_qp=.FALSE.
 if (allocated(Ken%Eo)) l_qp=maxval(abs(Ken%Eo-Ken%E))>1.E-6_SP
 do it=1,nh
   E_ref(it)=real(BSS_eh_E(it),DP)
   if (.not.l_exc.and.l_qp) then
     ! c at k, v at k-q (K_Transition_check): ikv = ik at q=0. Explicit anti-resonant
     ! rows carry their swapped bands in the table; derived ones mirror row it-n.
     if (l_BS_ares_from_res.and.it>n) then
       E_ref(it)=-E_ref(it-n)
       cycle
     endif
     ik =Xk%sstar(BSS_eh_table(it,1),1)
     ikv=Xk%sstar(qindx_X(iq,BSS_eh_table(it,1),1),1)
     E_ref(it)=real(Ken%Eo(BSS_eh_table(it,3),ik ,BSS_eh_table(it,4))-&
&                   Ken%Eo(BSS_eh_table(it,2),ikv,BSS_eh_table(it,5)),DP)
   endif
 enddo
 do ig=1,ng
   ! as the BSE exchange (1/bare_qpg**2): complex and signed with a Coulomb cutoff
   d(ig)=sqrt(4._DP*pi)/cmplx(bare_qpg(iq,ig),kind=DP)
 enddo
 !
 ! G set of the kernel: all, or the in-plane ones (BSEGinplane: the exchange acts on them only,
 ! so chib restricted to them obeys its own Dyson equation and the kernel is exact there)
 allocate(S(ng))
 ns=0
 do ig=1,ng
   if (BS_G_inplane.and.abs(g_vec(ig,3))>1.E-5_SP) cycle
   ns=ns+1
   S(ns)=ig
 enddo
 if (S(1)/=1) call error('[Chi/BSK] BSEChiOut: G=0 must be in the kernel G set')
 if (BS_G_inplane) call msg('r','[Chi/BSK] BSEGinplane: kernel on the in-plane G of the basis',(/ns,ng/))
 !
 l_full_L=STRING_match(BSE_L_kind,"full")
 call msg('r','[Chi/BSK] BSEChiOut kernel reference',trim(BS_K_Chi_out))
 call msg('r','[Chi/BSK] BSE momentum index',iq)
 if (l_BS_ares_from_res)      call msg('r','[Chi/BSK] anti-resonant rows derived from the resonant ones')
 if (.not.l_BS_ares_from_res) call msg('r','[Chi/BSK] anti-resonant rows: explicit transitions')
 if (l_full_L)      call msg('r','[Chi/BSK] exchange with G=0 (Lkind full): P^-1 = chib^-1 + v')
 if (.not.l_full_L) call msg('r','[Chi/BSK] exchange without G=0 (Lkind bar): P^-1 = chib^-1 + vbar')
 call msg('r','[Chi/BSK] QP-corrected BSE transitions',l_qp)
 ! Partly filled bands at q=0: the intraband (zero-energy) transitions are not in this BSE,
 ! nor in the reference bubble, so the kernel lacks the free-carrier part at this q only
 if (iq==1.and.any(Ken%nbf(:n_sp_pol)/=Ken%nbm(:n_sp_pol))) call warning('[Chi/BSK] partly filled bands at q=0: '//&
&  'no intraband transitions in this BSE or kernel (present at finite q), and none in W without a Drude term')
 call msg('r','[Chi/BSK] spinor states (two components, spin_occ = 1)',n_spinor==2)
 call msg('r','[Chi/BSK] lowest BSE transition energy (gap of the window) [eV]',real(minval(BSS_eh_E(1:n))*HA2EV,SP))
 if (l_exc.and..not.l_qp) call warning('[Chi/BSK] BSEChiOut= "'//trim(BS_K_Chi_out)//&
&  '" on KS transitions: the reference bubble is the KS one')
 !
 ! Frequencies: z=0 first, then the BSE grid. A static kernel is the same at every z and the
 ! static Casida reads z = 0 only: z = 0 alone (no BSE response is solved on the grid)
 !
 nw=W%n_freqs+1
 if (l_nqs) nw=1
 if (l_nqs) call msg('r','[Chi/BSK] static kernel: z = 0 only (the BSE frequency grid is not used)')
 allocate(zz(nw),err_w(nw),rcp_w(nw))
 zz(1)=(0._DP,0._DP)
 if (nw>1) zz(2:)=cmplx(W%p(:),kind=DP)
 !
 call Chi_alloc(ng,nw)
 Chi_freqs=cmplx(zz,kind=SP)
 allocate(H0(nh,nh),head(nw))
 H0=cmplx(BS_mat,kind=DP)
 !
 ! BSEChiSolver= "diago": H0 = R diag(Ex) R^-1 once; chib(z) is then a sum over the eigenvalues
 l_diago=trim(BS_K_Chi_solver)=='diago'.and..not.l_nqs
 if (.not.l_nqs) call msg('r','[Chi/BSK] BSEChiSolver (BSE response chib)',trim(BS_K_Chi_solver))
 if (l_nqs.and.trim(BS_K_Chi_solver)=='diago') &
&  call msg('r','[Chi/BSK] BSEChiSolver= "diago" not used: a static kernel needs no BSE response')
 if (l_diago) then
   call timing('ChiExport diago',OPR='start')
   allocate(Ex(nh),Pv(ng,nh),Qv(nh,ng))
   call TDDFT_Chi_spectral_setup(H0,Vf,sf,Ex,Pv,Qv,rc_R,ierr)
   diago_err=0._DP
   if (ierr==0) then
     call msg('r','[Chi/BSK] diago: max |Im E| [eV], reciprocal condition number of the eigenvectors',&
&             (/real(maxval(abs(aimag(Ex)))*HA2EV,SP),real(rc_R,SP)/))
     allocate(chib(ng,ng),chi0(ng,ng))
     do is=1,2
       iw=1
       if (is==2) iw=1+nw/2
       call TDDFT_Chi_full_response(zz(iw),H0,Vf,sf,Chi_dyn_c,chib,ierr)
       if (ierr/=0) exit
       call TDDFT_Chi_spectral_response(zz(iw),Ex,Pv,Qv,Chi_dyn_c,chi0,ierr)
       if (ierr/=0) exit
       diago_err=max(diago_err,maxval(abs(chi0-chib))/max(maxval(abs(chib)),tiny(1._DP)))
     enddo
     deallocate(chib,chi0)
   endif
   call timing('ChiExport diago',OPR='stop')
   if (ierr/=0.or.diago_err>diago_tol) then
     if (ierr/=0) call warning('[Chi/BSK] BSEChiSolver= "diago": diagonalization or its check failed with code '//&
&      trim(intc(ierr))//'; using "solve"')
     if (ierr==0) call warning('[Chi/BSK] BSEChiSolver= "diago" differs from "solve" by '//&
&      trim(real2ch(real(diago_err,SP)))//' (relative); using "solve"')
     l_diago=.FALSE.
     deallocate(Ex,Pv,Qv)
   else
     call msg('r','[Chi/BSK] diago vs solve at z=0 and mid-grid (max relative difference)',real(diago_err,SP))
   endif
 endif
 !
 ! MDR and NQ: the exchange-free matrix M_W = M - X over the G of the exchange (S, without G=0
 ! unless Lkind full), split by TDDFT_Chi_exchange_free_split into Ed and Hw (Koff): MDR moves
 ! the W-part diagonal Wd into the energies, NQ keeps Ed = E and the whole W part in Hw.
 ! Kd keeps the diagonal of Hw (MDR: zero; NQ: Wd), so that M_W = Hw + diag(Ed) can be rebuilt
 if (l_mdr.or.l_nq.or.l_nqs) then
   if (l_mdr) call msg('r','[Chi/BSK] MDR kernel: diagonal of W in the energies, off-diagonal W to first order')
   if (l_nq)  call msg('r','[Chi/BSK] NQ kernel: chi0^-1 T2 chi0^-1, all of W (diagonal included) to first order')
   if (l_nqsa) call msg('r','[Chi/BSK] NQSA kernel: static, the W part of the TDA BSE with the inverse of the pair '//&
&                       'functions element by element (1/v)')
   if (l_nqs.and..not.l_nqsg.and..not.l_nqsa) call msg('r','[Chi/BSK] NQS kernel: static, c S v^H fxc v S = '//&
&    'the W part of the BSE (inverse in (transition, G), SVD)')
   if (l_nqsg) call msg('r','[Chi/BSK] NQSG kernel: static, the W part of the TDA BSE with the inverse of the pair '//&
&                       'functions per G (all (v k1, c k2) pairs)')
   allocate(Hw(nh,nh),Ed(nh),Wd(nh),Kd(nh),xg(ng))
   xg=.FALSE.
   xg(S(:ns))=.TRUE.
   if (.not.l_full_L) xg(1)=.FALSE.
   ! "nqs" uses the "nq" split: Ed = E and Hw = the whole W part
   if (l_nqs) then
     call TDDFT_Chi_exchange_free_split('nq',H0,Vf,sf,d,xg,Chi_dyn_c,E_ref,Hw,Ed,Wd,ierr)
   else
     call TDDFT_Chi_exchange_free_split(trim(BS_K_Chi_out),H0,Vf,sf,d,xg,Chi_dyn_c,E_ref,Hw,Ed,Wd,ierr)
   endif
   if (ierr/=0) call error('[Chi/BSK] BSEChiOut: exchange-free split failed with code '//trim(intc(ierr)))
   call msg('r','[Chi/BSK] diagonal of the W part (resonant rows) [eV]: min, mean, max',&
&           real((/minval(real(Wd(:n))),sum(real(Wd(:n)))/real(n,DP),maxval(real(Wd(:n)))/)*HA2EV,SP))
   do it=1,nh
     Kd(it)=Hw(it,it)
   enddo
   deallocate(xg)
   !
   ! Prototype dump (env YAMBO_CHI_PROTO_DUMP=<file>): rows, vertices, BSE matrix and its W part,
   ! as a stream binary for sbin/chi_tools/proto (kernel prototypes outside Yambo)
   call get_environment_variable('YAMBO_CHI_PROTO_DUMP',dump_name,status=ierr)
   if (ierr==0.and.len_trim(dump_name)>0) then
     open(newunit=iu,file=trim(dump_name),access='stream',form='unformatted',status='replace')
     write(iu) n,nh,ng,ns
     write(iu) Chi_dyn_c
     write(iu) E_ref,sf,df,d
     write(iu) S(:ns)
     write(iu) BSS_eh_table(:nh,:5)
     write(iu) real(g_vec(:ng,:),DP)
     write(iu) Vf,H0,Hw
     close(iu)
     call msg('r','[Chi/BSK] prototype dump written',trim(dump_name))
   endif
 endif
 !
 ! NQS: the static kernel once, on the G set S, from all rows ("nqs") or the resonant ones
 ! ("nqs-res", TDA). Exact (Kf = W part) when the pair functions on S have rank nr
 nr=nh
 if (l_nqs_res) nr=n
 if (l_nqs.and..not.l_nqsg.and..not.l_nqsa) then
   allocate(fq(ns,ns),Mq(nr,nr),Tq(ns,nr))
   call TDDFT_Chi_static_nq_kernel(Hw(:nr,:nr),Vf(S(:ns),:nr),sf(:nr),Chi_dyn_c,nqs_tol,fq,nqs_rank,&
&                                  nqs_sv,nqs_resid,ierr)
   if (ierr/=0) call error('[Chi/BSK] NQS: static kernel failed with code '//trim(intc(ierr)))
   if (l_nqs_res)      call msg('r','[Chi/BSK] NQS: resonant rows only (TDA kernel); use it with BSEmod= "resonant"')
   if (.not.l_nqs_res) call msg('r','[Chi/BSK] NQS: all rows (coupling kernel); use it with BSEmod= "coupling"')
   call msg('r','[Chi/BSK] NQS: transitions (rows), G vectors, rank of the pair functions',(/nr,ns,nqs_rank/))
   call msg('r','[Chi/BSK] NQS: smallest kept/largest singular value, residual |Kf - W|/|W|',&
&           (/real(nqs_sv(2),SP),real(nqs_resid,SP)/))
   if (nqs_resid>1.E-6_DP) call warning('[Chi/BSK] NQS: the kernel does not reproduce the W part (residual '//&
&    trim(real2ch(real(nqs_resid,SP)))//'): fewer G than transitions or nearly dependent pair functions. '//&
&    'Exact needs rank = transitions: raise BSENGfxc = BSENGexx (3D G, without BSEGinplane)')
 else if (l_nqsg) then
   ! States of the resonant transitions (v at k, c at k: q = 0): valence (k, v), conduction (k, c)
   allocate(map_v(BS_bands(1):BS_bands(2),Xk%nbz),map_c(BS_bands(1):BS_bands(2),Xk%nbz))
   allocate(kv(n),bv(n),kc(n),bc(n),iv(n),ic(n))
   map_v=0
   map_c=0
   na=0
   na_c=0
   do it=1,n
     ik=BSS_eh_table(it,1)
     if (map_v(BSS_eh_table(it,2),ik)==0) then
       na=na+1
       map_v(BSS_eh_table(it,2),ik)=na
       kv(na)=ik
       bv(na)=BSS_eh_table(it,2)
     endif
     if (map_c(BSS_eh_table(it,3),ik)==0) then
       na_c=na_c+1
       map_c(BSS_eh_table(it,3),ik)=na_c
       kc(na_c)=ik
       bc(na_c)=BSS_eh_table(it,3)
     endif
     iv(it)=map_v(BSS_eh_table(it,2),ik)
     ic(it)=map_c(BSS_eh_table(it,3),ik)
   enddo
   if (na/=na_c) call error('[Chi/BSK] NQSG: '//trim(intc(na))//' valence and '//trim(intc(na_c))//&
&    ' conduction states: the per-G matrix of the pairs is not square. Use as many valence as conduction '//&
&    'bands (BSEBands VB | VB+1) and no transition window cut')
   if (ns<2) call error('[Chi/BSK] NQSG: the kernel G set needs G vectors beyond G=0')
   call msg('r','[Chi/BSK] NQSG: resonant rows only (TDA kernel); use it with BSEmod= "resonant"')
   call msg('r','[Chi/BSK] NQSG: transitions (rows), G vectors, all (v k1, c k2) pairs',(/n,ns,na*na/))
   allocate(Xpair(na,na,ns),vpg(n,ns))
   call K_Chi_cross_pairs(Xk,na,kv(:na),bv(:na),kc(:na),bc(:na),S(:ns),ns,Xpair)
   ! On the diagonal (k1 = k2) the pairs are the Chi vertices: the same scatter_Bamp call at G > 0
   nqsg_diag=0._DP
   nqsg_nrm=0._DP
   do it=1,n
     do ig=2,ns
       nqsg_diag=max(nqsg_diag,abs(cmplx(Xpair(iv(it),ic(it),ig),kind=DP)-Vf(S(ig),it)))
       nqsg_nrm=max(nqsg_nrm,abs(Vf(S(ig),it)))
     enddo
   enddo
   nqsg_diag=nqsg_diag/max(nqsg_nrm,tiny(1._DP))
   call msg('r','[Chi/BSK] NQSG: diagonal of the pair matrices vs the Chi vertices (G>0, max relative difference)',&
&           real(nqsg_diag,SP))
   if (nqsg_diag>1.E-5_DP) call error('[Chi/BSK] NQSG: the pair functions at k1 = k2 differ from the Chi vertices '//&
&    '(relative '//trim(real2ch(real(nqsg_diag,SP)))//'): k or symmetry index error, no kernel')
   ! the diagonal is the vertex itself, its G = 0 element the optical head
   do it=1,n
     Xpair(iv(it),ic(it),:)=cmplx(Vf(S(:ns),it),kind=SP)
   enddo
   allocate(rc_g(ns),vp_g(ns))
   call TDDFT_Chi_perG_inverse(Xpair,iv,ic,vpg,nqsg_rc,nqsg_dev,ierr,rc_g,vp_g)
   if (ierr==23) call error('[Chi/BSK] NQSG: the pair matrix is singular at some G: no per-G inverse')
   if (ierr/=0) call error('[Chi/BSK] NQSG: per-G inverse failed with code '//trim(intc(ierr)))
   deallocate(Xpair)
   allocate(fq(ns,ns),Mq(nr,nr),Tq(ns,nr))
   call TDDFT_Chi_static_nq_contract(Hw(:nr,:nr),Vf(S(:ns),:nr),vpg,sf(:nr),Chi_dyn_c,fq,nqs_resid,ierr)
   if (ierr/=0) call error('[Chi/BSK] NQSG: kernel contraction failed with code '//trim(intc(ierr)))
   call msg('r','[Chi/BSK] NQSG: smallest rcond of the per-G pair matrices, |Phi+ Phi - 1|/|1|, residual |Kf - W|/|W|',&
&           (/real(nqsg_rc,SP),real(nqsg_dev,SP),real(nqs_resid,SP)/))
   if (nqsg_rc<Chi_rcond_floor) call warning('[Chi/BSK] NQSG: a per-G pair matrix has rcond '//&
&    trim(real2ch(real(nqsg_rc,SP)))//' (below ChiRcondMin): its inverse amplifies round-off')
   ! where the inverse blows up: how many G are ill-conditioned, and the five worst
   ng_bad=(/count(rc_g<1.E-10_DP),count(rc_g<1.E-8_DP),count(rc_g<1.E-6_DP)/)
   call msg('r','[Chi/BSK] NQSG: G with per-G rcond below 1e-10, 1e-8, 1e-6, and all G',(/ng_bad,ns/))
   ! the loop below overwrites the worst rc_g: keep the one of G = 0
   rc_g0=rc_g(1)
   do iw5=1,min(5,ns)
     i_worst(iw5)=minloc(rc_g,dim=1)
     call msg('r','[Chi/BSK] NQSG: worst G '//trim(intc(iw5))//': index, G [iku], rcond, max |vp v|',&
&             (/real(S(i_worst(iw5)),SP),g_vec(S(i_worst(iw5)),:),real(rc_g(i_worst(iw5)),SP),&
&               real(vp_g(i_worst(iw5)),SP)/))
     rc_g(i_worst(iw5))=huge(1._DP)
   enddo
   call msg('r','[Chi/BSK] NQSG: G = 0: rcond, max |vp v|; largest max |vp v| over G',&
&           (/real(rc_g0,SP),real(vp_g(1),SP),real(maxval(vp_g),SP)/))
   deallocate(rc_g,vp_g)
   ! no response is inverted in the frequency loop
   nqs_sv=1._DP
   deallocate(map_v,map_c,kv,bv,kc,bc,iv,ic,vpg)
 else if (l_nqsa) then
   call msg('r','[Chi/BSK] NQSA: resonant rows only (TDA kernel); use it with BSEmod= "resonant"')
   call msg('r','[Chi/BSK] NQSA: transitions (rows), G vectors',(/n,ns/))
   allocate(vpg(n,ns),Pd(n,n))
   call TDDFT_Chi_elementwise_inverse(Vf(S(:ns),:n),vpg,nqsg_rc,ierr)
   if (ierr==24) call error('[Chi/BSK] NQSA: a pair function is zero at some G: no element-wise inverse')
   if (ierr/=0) call error('[Chi/BSK] NQSA: element-wise inverse failed with code '//trim(intc(ierr)))
   ! |vp v - 1|: how far 1/v is from an inverse over G (slide 1)
   call zgemm('N','N',n,n,ns,(1._DP,0._DP),vpg,n,Vf(S(:ns),:n),ns,(0._DP,0._DP),Pd,n)
   do it=1,n
     Pd(it,it)=Pd(it,it)-(1._DP,0._DP)
   enddo
   nqsg_dev=sqrt(sum(abs(Pd)**2)/real(n,DP))
   allocate(fq(ns,ns),Mq(nr,nr),Tq(ns,nr))
   call TDDFT_Chi_static_nq_contract(Hw(:nr,:nr),Vf(S(:ns),:nr),vpg,sf(:nr),Chi_dyn_c,fq,nqs_resid,ierr)
   if (ierr/=0) call error('[Chi/BSK] NQSA: kernel contraction failed with code '//trim(intc(ierr)))
   call msg('r','[Chi/BSK] NQSA: min/max |v|, |Phi+ Phi - 1|/|1|, residual |Kf - W|/|W|',&
&           (/real(nqsg_rc,SP),real(nqsg_dev,SP),real(nqs_resid,SP)/))
   nqs_sv=1._DP
   deallocate(vpg,Pd)
 endif
 if (l_nqs) then
   ! E + Kf, Kf = c S v^H fxc v S: the matrix whose response is the P of this kernel
   call zgemm('N','N',ns,nr,ns,(1._DP,0._DP),fq,ns,Vf(S(:ns),:nr),ns,(0._DP,0._DP),Tq,ns)
   call zgemm('C','N',nr,nr,ns,cmplx(Chi_dyn_c,0._DP,kind=DP),Vf(S(:ns),:nr),ns,Tq,ns,(0._DP,0._DP),Mq,nr)
   do jg=1,nr
     do ig=1,nr
       Mq(ig,jg)=sf(ig)*Mq(ig,jg)*sf(jg)
     enddo
     Mq(jg,jg)=Mq(jg,jg)+E_ref(jg)
   enddo
   deallocate(Tq)
 endif
 err_w=0
 head=(0._DP,0._DP)
 Chi_rcond=0._SP
 rcp_w=0._SP
 ! rcond of the two inverted matrices and of P^-1 (inverted back to P)
 rc_lab='(reference bubble, BSE response, P^-1)'
 if (l_mdr) rc_lab='(reference bubble, shifted bubble p0, P^-1)'
 if (l_nq)  rc_lab='(reference bubble, reference bubble, P^-1)'
 if (l_nqs) rc_lab='(NQS: smallest kept singular value twice, 1: no inverse)'
 if (l_nqsg) rc_lab='(NQSG: 1, 1, 1: no inverse in the frequency loop)'
 if (l_nqsa) rc_lab='(NQSA: 1, 1, 1: no inverse in the frequency loop)'
 !
 ! z=0 alone first: a failure or an rcond below the floor there skips the frequency loop
 do ipass=1,2
   iw_range=(/1,1/)
   if (ipass==2) iw_range=(/2,nw/)
   !$omp parallel default(shared) private(iw,chib,chi0,f,Pm,rc,rp,ierr,chs,c0s,fs,Ps)
   allocate(chib(ng,ng),chi0(ng,ng),f(ng,ng),Pm(ng,ng))
   allocate(chs(ns,ns),c0s(ns,ns),fs(ns,ns),Ps(ns,ns))
   !$omp do schedule(dynamic)
   do iw=iw_range(1),iw_range(2)
     ierr=0
     if (l_nqs) then
       chib=(0._DP,0._DP)
     else if (l_diago) then
       call TDDFT_Chi_spectral_response(zz(iw),Ex,Pv,Qv,Chi_dyn_c,chib,ierr)
     else
       call TDDFT_Chi_full_response(zz(iw),H0,Vf,sf,Chi_dyn_c,chib,ierr)
     endif
     if (ierr==0) then
       head(iw)=chib(1,1)
       call TDDFT_Chi_full_bubble(zz(iw),E_ref(:nr),Vf(:,:nr),sf(:nr),Chi_dyn_c,chi0)
       ! kernel on the G set S (all G unless BSEGinplane), zero outside it
       chs=chib(S(:ns),S(:ns))
       c0s=chi0(S(:ns),S(:ns))
       if (l_nqs) then
         ! static kernel; P = response of E + Kf on its rows (no inverse of chi0: with as many
         ! G as transitions chi0 is singular)
         fs=fq
         call TDDFT_Chi_full_response(zz(iw),Mq,Vf(S(:ns),:nr),sf(:nr),Chi_dyn_c,Ps,ierr)
         rc=nqs_sv(2)
         rp=1._DP
       else if (l_mdr.or.l_nq) then
         ! NQ: with Ed = E the shifted bubble is chi0 (checked below), dP1 is T2, and chi0 is
         ! passed in both slots of TDDFT_Chi_kernel_mdr: fxc = chi0^-1 T2 chi0^-1
         call TDDFT_Chi_first_order_kernel(trim(BS_K_Chi_out),zz(iw),Ed,Hw,Vf,sf,Chi_dyn_c,S(:ns),c0s,&
&                                          d(S(:ns)),fs,Ps,rc,ierr,rcond_P=rp)
       else
         call TDDFT_Chi_kernel_from_response(c0s,chs,d(S(:ns)),.TRUE.,fs,Ps,rc,ierr,exch_head=l_full_L,&
&                                            rcond_P=rp)
       endif
       f=(0._DP,0._DP)
       Pm=(0._DP,0._DP)
       f(S(:ns),S(:ns))=fs
       Pm(S(:ns),S(:ns))=Ps
     endif
     err_w(iw)=ierr
     if (ierr==0) then
       Chi_0(:,:,iw)=cmplx(chi0,kind=SP)
       Chi_P(:,:,iw)=cmplx(Pm,kind=SP)
       Chi_fxc(:,:,iw)=cmplx(f,kind=SP)
       Chi_rcond(:,iw)=real(rc,SP)
       rcp_w(iw)=real(rp,SP)
     endif
   enddo
   !$omp end do
   deallocate(chib,chi0,f,Pm,chs,c0s,fs,Ps)
   !$omp end parallel
   if (ipass==1) then
     if (err_w(1)/=0) exit
     if (min(minval(Chi_rcond(:,1)),rcp_w(1))<Chi_rcond_floor) exit
   endif
 enddo
 !
 ! A failed kernel is not written; the BSE solver of this run still gives its spectrum
 n_bad=count(err_w/=0)
 l_chi_ok=n_bad==0
 if (.not.l_chi_ok) then
   do iw=1,nw
     if (err_w(iw)/=0) exit
   enddo
   call warning('[Chi/BSK] BSEChiOut failed at '//trim(intc(n_bad))//' frequencies; first at '//&
&    trim(real2ch(real(real(zz(iw))*HA2EV,SP)))//' eV with code '//trim(intc(err_w(iw)))//&
&    ' (31/32: reduce BSENGfxc). No ndb.Chi is written; the BSE solver continues')
 else if (min(minval(Chi_rcond(:,1)),rcp_w(1))<Chi_rcond_floor) then
   l_chi_ok=.FALSE.
   call msg('r','[Chi/BSK] rcond at z=0 '//trim(rc_lab),(/Chi_rcond(:,1),rcp_w(1)/))
   call warning('[Chi/BSK] BSEChiOut: ill-conditioned response at z=0 (rcond below ChiRcondMin), frequency loop '//&
&    'skipped; reduce BSENGexx/BSENGfxc for this band window. No ndb.Chi is written; the BSE solver continues')
 else
   call msg('r','[Chi/BSK] minimum rcond '//trim(rc_lab),(/minval(Chi_rcond(1,:)),minval(Chi_rcond(2,:)),minval(rcp_w)/))
   if (min(minval(Chi_rcond),minval(rcp_w))<Chi_rcond_floor) then
     l_chi_ok=.FALSE.
     call warning('[Chi/BSK] BSEChiOut: ill-conditioned response (rcond below ChiRcondMin); reduce BSENGexx/BSENGfxc '//&
&      'for this band window. No ndb.Chi is written; the BSE solver continues')
   endif
 endif
 if (allocated(Ex)) deallocate(Ex,Pv,Qv)
 ! a static-kernel run skips the BSE solver (K_solvers): without the kernel it has no result
 if (.not.l_chi_ok.and.l_nqs) call error('[Chi/BSK] BSEChiOut= "'//trim(BS_K_Chi_out)//&
&  '": static kernel export failed (see the warning above); no ndb.Chi and no BSE spectrum')
 if (.not.l_chi_ok) then
   if (l_mdr.or.l_nq.or.l_nqs) deallocate(Hw,Ed,Wd,Kd)
   if (l_nqs) deallocate(fq,Mq)
   call Chi_free()
   call Chi_dyn_free()
   deallocate(E_ref,d,Vf,sf,df,zz,err_w,rcp_w,H0,head,S)
   call timing('ChiExport',OPR='stop')
   return
 endif
 !
 ! Head check, valid at any q: the G=0 element of chib (our vertices) must be Yambo's own
 ! coupled response, built from its oscillators BSS_dipoles_opt on every row of BS_mat:
 ! the fxc=0 limit of the Casida solver, scaled by c.
 ! Static kernels: one probe frequency below the window, with a broadening (one solve of the
 ! BSE matrix here instead of one per BSE frequency)
 allocate(F0(ng,ng))
 F0=(0._DP,0._DP)
 if (l_nqs) then
   nchk=1
   zc(1)=cmplx(0.5_DP*minval(abs(E_ref(:n))),0.01_DP,kind=DP)
   allocate(chib(ng,ng))
   call TDDFT_Chi_full_response(zc(1),H0,Vf,sf,Chi_dyn_c,chib,ierr)
   hc(1)=chib(1,1)
   if (ierr/=0) hc(1)=(0._DP,0._DP)
   deallocate(chib)
 else
   nchk=9
   do is=1,9
     iws(is)=max(2,min(nw,2+((nw-2)*(is-1))/8))
     zc(is)=zz(iws(is))
     hc(is)=head(iws(is))
   enddo
 endif
 rr=(0._DP,0._DP)
 do is=1,nchk
   call TDDFT_Chi_full_dynamic_response(zc(is),H0,F0,Vf,sf,Chi_dyn_c,df,rr(is),ierr)
   if (ierr/=0) rr(is)=(0._DP,0._DP)
 enddo
 ! best complex scale lam (exactly c when the conventions agree), then the residual
 lam=sum(conjg(rr(:nchk))*hc(:nchk))/max(sum(abs(rr(:nchk))**2),tiny(1._DP))
 head_err=sqrt(sum(abs(hc(:nchk)-lam*rr(:nchk))**2)/max(sum(abs(hc(:nchk))**2),tiny(1._DP)))
 call msg('r','[Chi/BSK] head of the exported response vs the BSE response: residual, |scale/c|, arg(scale)',&
&         (/real(head_err,SP),real(abs(lam)/Chi_dyn_c,SP),real(atan2(aimag(lam),real(lam)),SP)/))
 ! one probe (static kernels): lam fits it exactly, so head_err is 0; check the phase of lam too
 if (head_err>1.E-4_DP.or.abs(abs(lam)/Chi_dyn_c-1._DP)>1.E-4_DP.or.&
&    (nchk==1.and.abs(atan2(aimag(lam),real(lam)))>1.E-4_DP)) &
&  call warning('[Chi/BSK] the exported G=0 response differs from the BSE one: '//&
&    'vertex or anti-resonant convention mismatch at this q, the kernel is not the BSE one')
 deallocate(F0)
 !
 ! NQ: the bubble of the MDR route with Ed = E must be the reference bubble
 if (l_nq) then
   allocate(chi0(ng,ng),p0(ng,ng),dpm(ng,ng))
   call TDDFT_Chi_full_bubble(zz(iws(5)),E_ref,Vf,sf,Chi_dyn_c,chi0)
   call TDDFT_Chi_mdr_response(zz(iws(5)),Ed,Hw,Vf,sf,Chi_dyn_c,p0,dpm)
   call msg('r','[Chi/BSK] NQ: bubble with Ed = E vs the reference bubble (max relative difference)',&
&           real(maxval(abs(p0-chi0))/max(maxval(abs(chi0)),tiny(1._DP)),SP))
   deallocate(chi0,p0,dpm)
 endif
 !
 ! MDR and NQ: the exchange-free matrix must give the exact P of this BSE (P^-1 = chib^-1 + vbar)
 if (l_mdr.or.l_nq) then
   allocate(chib(ng,ng),chi0(ng,ng),chs(ns,ns),c0s(ns,ns),fs(ns,ns),Ps(ns,ns),p0s(ns,ns))
   do it=1,nh
     Hw(it,it)=Kd(it)+Ed(it)
   enddo
   mdr_err=0._DP
   mdr_nrm=0._DP
   do is=1,9,4
     call TDDFT_Chi_full_response(zz(iws(is)),H0,Vf,sf,Chi_dyn_c,chib,ierr)
     if (ierr/=0) cycle
     call TDDFT_Chi_full_bubble(zz(iws(is)),E_ref,Vf,sf,Chi_dyn_c,chi0)
     chs=chib(S(:ns),S(:ns))
     c0s=chi0(S(:ns),S(:ns))
     call TDDFT_Chi_kernel_from_response(c0s,chs,d(S(:ns)),.TRUE.,fs,Ps,rc,ierr,exch_head=l_full_L)
     if (ierr/=0) cycle
     call TDDFT_Chi_full_response(zz(iws(is)),Hw,Vf,sf,Chi_dyn_c,chib,ierr)
     if (ierr/=0) cycle
     p0s=chib(S(:ns),S(:ns))
     do jg=1,ns
       do ig=1,ns
         mdr_err=max(mdr_err,abs((p0s(ig,jg)-Ps(ig,jg))*d(S(ig))*d(S(jg))))
         mdr_nrm=max(mdr_nrm,abs(Ps(ig,jg)*d(S(ig))*d(S(jg))))
       enddo
     enddo
   enddo
   do it=1,nh
     Hw(it,it)=Kd(it)
   enddo
   call msg('r','[Chi/BSK] '//trim(lab)//': P of the exchange-free matrix vs the exact P (max relative difference)',&
&           real(mdr_err/max(mdr_nrm,tiny(1._DP)),SP))
   if (mdr_err>1.E-4_DP*mdr_nrm) call warning('[Chi/BSK] '//trim(lab)//&
&    ': the exchange removed from the BSE matrix is not its exchange')
   deallocate(chib,chi0,chs,c0s,fs,Ps,p0s,Hw,Ed,Wd,Kd)
 endif
 !
 ! NQS: the response of E + Kf against that of the exchange-free BSE matrix E + W on the same
 ! rows: equal when the kernel is exact (residual 0)
 if (l_nqs) then
   allocate(chib(ns,ns),Ps(ns,ns))
   do it=1,nh
     Hw(it,it)=Kd(it)+Ed(it)
   enddo
   nqs_err=0._DP
   nqs_nrm=0._DP
   ! at the probe frequency of the head check
   call TDDFT_Chi_full_response(zc(1),Mq,Vf(S(:ns),:nr),sf(:nr),Chi_dyn_c,Ps,ierr)
   if (ierr==0) call TDDFT_Chi_full_response(zc(1),Hw(:nr,:nr),Vf(S(:ns),:nr),sf(:nr),Chi_dyn_c,chib,ierr)
   if (ierr==0) then
     nqs_err=maxval(abs(Ps-chib))
     nqs_nrm=maxval(abs(chib))
   endif
   call msg('r','[Chi/BSK] NQS: response of E + Kf vs the exchange-free BSE response (max relative difference)',&
&           real(nqs_err/max(nqs_nrm,tiny(1._DP)),SP))
   deallocate(chib,Ps,Hw,Ed,Wd,Kd,fq,Mq)
 endif
 !
 ! The static kernel must be Hermitian (on the scale |q+G| fxc |q+G'| where all blocks are O(1))
 !
 herm=0._DP
 scale_max=0._DP
 do jg=1,ng
   do ig=1,ng
     herm=max(herm,abs(Chi_fxc(ig,jg,1)-conjg(Chi_fxc(jg,ig,1)))/abs(d(ig)*d(jg)))
     scale_max=max(scale_max,abs(Chi_fxc(ig,jg,1))/abs(d(ig)*d(jg)))
   enddo
 enddo
 call msg('r','[Chi/BSK] static fxc head [Ha] and relative anti-Hermitian part',&
&         (/real(Chi_fxc(1,1,1)),real(herm/max(scale_max,tiny(1._DP)),SP)/))
 !
 ! Heads on the BSE grid: local minima of |P_00| are zeros of the response, and between
 ! excitons they give poles of the exact kernel, local maxima of -Im q^2 fxc_00 (Gulevich et
 ! al., PRB 107, 165118 (2023)): physical structure, not a numerical artefact
 a_max=0._SP
 p_max=0._SP
 do iw=2,nw
   a_max=max(a_max,-aimag(Chi_fxc(1,1,iw))*abs(bare_qpg(iq,1))**2)
   p_max=max(p_max,abs(Chi_P(1,1,iw)))
 enddo
 n_pole=0
 n_zero=0
 do iw=3,nw-1
   y0=-aimag(Chi_fxc(1,1,iw-1))*abs(bare_qpg(iq,1))**2
   y1=-aimag(Chi_fxc(1,1,iw  ))*abs(bare_qpg(iq,1))**2
   y2=-aimag(Chi_fxc(1,1,iw+1))*abs(bare_qpg(iq,1))**2
   if (y1>y0.and.y1>=y2.and.y1>0.2_SP*a_max.and.n_pole<6) then
     n_pole=n_pole+1
     w_pole(n_pole)=real(zz(iw))*HA2EV
   endif
   y0=abs(Chi_P(1,1,iw-1))
   y1=abs(Chi_P(1,1,iw  ))
   y2=abs(Chi_P(1,1,iw+1))
   if (y1<y0.and.y1<=y2.and.y1<0.5_SP*p_max.and.n_zero<6) then
     n_zero=n_zero+1
     w_zero(n_zero)=real(zz(iw))*HA2EV
   endif
 enddo
 if (n_zero>0) call msg('r','[Chi/BSK] head of P: local minima of |P_00| (response zeros) [eV]',w_zero(:n_zero))
 if (n_pole>0) call msg('r','[Chi/BSK] head of fxc: local maxima of -Im q^2 fxc_00 (kernel poles) [eV]',w_pole(:n_pole))
 !
 ! ndb.Chi in this job's directory
 !
 Chi_ng=ng
 Chi_n_freqs=nw
 Chi_QP_applied=l_qp
 Chi_G_db=''
 if (BS_G_inplane) Chi_G_db='BSEGinplane: exchange and fxc on the in-plane G (G_z=0) only'
 Chi_G_axis='REAL'
 Chi_G0_error=-1._SP
 Chi_optical_q0=0._SP
 Chi_optical_q0_known=iq==1
 if (iq==1) Chi_optical_q0=BSS_q0
 if (l_nqs) then
   Chi_G_mode='BSE-EXC'
   Chi_QP_action='NQS: static fxc, c S v^H fxc v S = BSE W part (SVD); P = response of E + that matrix'
   if (l_nqsg) Chi_QP_action='NQSG: static fxc, pair functions inverted per G (all k pairs); P = response of E + Kf'
   if (l_nqsa) Chi_QP_action='NQSA: static fxc, pair functions inverted element by element (1/v); P = response of E + Kf'
 else if (l_nq) then
   Chi_G_mode='BSE-EXC'
   Chi_QP_action='NQ: fxc = chi0^-1 T2 chi0^-1, all of W to first order; chi0 = bubble of the (QP) BSE energies'
 else if (l_mdr) then
   Chi_G_mode='BSE-EXC'
   Chi_QP_action='MDR: P to first order in the off-diagonal W; chi0 = bubble of the (QP) BSE energies'
 else if (l_exc) then
   Chi_G_mode='BSE-EXC'
   Chi_QP_action='P from the coupled BSE; chi0 = bubble of its (QP) transition energies'
 else
   Chi_G_mode='BSE-KS'
   Chi_QP_action='P from the coupled BSE; chi0 = KS bubble'
 endif
 Chi_convention='Bare vertices; P^-1 = chib^-1 + vbar from the BSE; fxc=chi0^-1-P^-1, unsymmetrized [Ha]; w1 = 0'
 if (l_full_L) Chi_convention='Bare vertices; P^-1 = chib^-1 + v (Lkind full) from the BSE; fxc=chi0^-1-P^-1 [Ha]; w1 = 0'
 ! NQS: the kernel reproduces the exchange-free BSE matrix (coupling, or its resonant block)
 if (l_nqs) then
   Chi_convention='NQS (coupling): static fxc, c S v^H fxc v S = BSE W part [Ha]; w1 = 0'
   if (l_nqs_res) Chi_convention='NQS (resonant only): static fxc, c S v^H fxc v S = TDA BSE W part [Ha]; w1 = 0'
   if (l_nqsg) Chi_convention='NQS (resonant only) per-G inverse: static fxc from the TDA BSE W part [Ha]; w1 = 0'
   if (l_nqsa) Chi_convention='NQS (resonant only) 1/v inverse: static fxc from the TDA BSE W part [Ha]; w1 = 0'
   if (l_full_L) Chi_convention=trim(Chi_convention)//' (Lkind full)'
 endif
 call X_reset(X_io)
 X_io%ib=BS_bands
 X_io%ng=ng
 call W_reset(W_io)
 call W_duplicate(W,W_io)
 ! One header per run (it holds |q+G| of every q); each q appends its fragment. Run q=1
 ! first in a multi-q job (BSEQptR 1 | n) to keep the optical q0 of the header.
 if (.not.header_done) then
   ! A serial for this export (tenths of a second in the month, below 2^24 to be exact in the
   ! single-precision record), written in the header and in every q fragment of this run
   call date_and_time(values=dt)
   Chi_serial=1+mod(((dt(3)*24+dt(5))*60+dt(6))*600+dt(7)*10+dt(8)/100,16777215)
   ! Occupations of these BSE levels, checked by the Casida run (BSKmod="CHI")
   Chi_occ_bands=BS_bands
   Chi_occ_nk=Ken%nk
   Chi_occ_nsp=n_sp_pol
   Chi_occ_nbf=minval(Ken%nbf(:n_sp_pol))
   Chi_occ_nbm=maxval(Ken%nbm(:n_sp_pol))
   Chi_occ_Tel=Tel
   call Chi_occ_alloc(with_E=.TRUE.)
   Chi_occupations=Ken%f(BS_bands(1):BS_bands(2),:,:)
   ! and the band energies of E_ref: KS for "full" with QP corrections, else those of this BSE
   Chi_occ_E=Ken%E(BS_bands(1):BS_bands(2),:,:)
   if (.not.l_exc.and.l_qp) Chi_occ_E=Ken%Eo(BS_bands(1):BS_bands(2),:,:)
   call io_control(ACTION=OP_WR_CL,COM=REP,SEC=(/1/),ID=ID)
   io_err=io_Chi(X_io,W_io,ID)
   if (io_err<0) call error('[Chi/BSK] cannot write the ndb.Chi header')
   call Chi_occ_free(.TRUE.)
   header_done=.TRUE.
 endif
 ! the number of resonant transitions, checked by the Casida run (window, bands, k)
 Chi_n_trans=n
 call io_control(ACTION=OP_APP_CL,COM=REP,SEC=(/2*iq,2*iq+1/),ID=ID)
 io_err=io_Chi(X_io,W_io,ID)
 Chi_n_trans=-1
 if (io_err<0) call error('[Chi/BSK] cannot write the ndb.Chi q fragment')
 call msg('r','[Chi/BSK] ndb.Chi written: G vectors, frequencies (z=0 first)',(/ng,nw/))
 !
 call W_reset(W_io)
 call Chi_free()
 call Chi_dyn_free()
 deallocate(E_ref,d,Vf,sf,df,zz,err_w,rcp_w,H0,head,S)
 !
 call timing('ChiExport',OPR='stop')
 !
end subroutine K_Chi_export
