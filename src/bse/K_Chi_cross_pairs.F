!
! License-Identifier: GPL
!
! Copyright (C) 2026 Adolfo Partida
!
! Authors: Adolfo Partida, with AI assistance (Claude Code)
!
subroutine K_Chi_cross_pairs(Xk,na,kv,bv,kc,bc,S,ns,X)
 !
 ! BSEChiOut= "nqsg-res": the pair functions of every (valence state, conduction state) pair of
 ! the BSE window, the matrix the UCF slides invert at each G (Phi(k1 v1; k2 c2; G), an
 ! (n_k n_v) x (n_k n_c) matrix). Valence state i1 = (bv, kv), conduction state i2 = (bc, kc),
 ! k in the BZ. With k2 - k1 = q + G0 from qindx_B (q a point of Yambo's q grid in the BZ, as
 ! for the W term of the BSE),
 !
 !   X(i1,i2,G) = conjg <c k2| e^{i(q+G).r} |v k1>      (scatter_Bamp, identity rotation of q)
 !
 ! in single precision, as rhotw (half the memory of the double-precision copy)
 !
 ! on the kernel G set S(1:ns) of the BSE G list, in the convention of the Chi vertices
 ! (TDDFT_ALDA_eh_space_G_collisions_R with l_bare: conjg(rhotw), is = c, os = v). For k1 = k2
 ! it is the Chi vertex of the transition (v k1 -> c k1) at G > 0; there q = 0 and scatter_Bamp
 ! sets G = 0 to zero, and K_Chi_export puts in the optical head of the vertices. Pairs with
 ! k1 /= k2 carry the momentum q + G of their own k difference, not the BSE momentum: that is
 ! the per-G reading of the slides, kept as written. q2 in isc%qs only marks q = 0 (1) or not
 ! (2): scatter_Bamp uses it for the G = 0 element alone (no USPP here: norm-conserving).
 !
 use pars,          ONLY:SP
 use R_lattice,     ONLY:bz_samp,qindx_B_max,qindx_B_load
 use BS,            ONLY:BS_bands,BS_n_g_fxc
 use D_lattice,     ONLY:idt_index
 use wave_func,     ONLY:WF
 use interfaces,    ONLY:WF_load,WF_free
 use collision_el,  ONLY:elemental_collision,elemental_collision_alloc,elemental_collision_free
 use openmp,        ONLY:OPENMP_update,master_thread,n_threads
 use LIVE_t,        ONLY:live_timing
 use pseudo,        ONLY:pp_is_uspp
 use stderr,        ONLY:intc
 use timing_m,      ONLY:timing
 !
 implicit none
 !
 type(bz_samp), intent(in)  :: Xk
 integer,       intent(in)  :: na,ns,kv(na),bv(na),kc(na),bc(na),S(ns)
 complex(SP),   intent(out) :: X(na,na,ns)
 !
 ! Work Space
 !
 type(elemental_collision) :: isc
 integer, external :: qindx_B_init,qindx_B_close
 integer, allocatable :: qg(:,:,:)
 integer :: ID,ID_frag,io_err,i1,i2,ig,iq_mark
 !
 call timing('ChiExport NQSG pairs',OPR='start')
 if (pp_is_uspp) call error('[Chi/BSK] NQSG: norm-conserving pseudopotentials only')
 if (any(S<1).or.any(S>BS_n_g_fxc)) call error('[Chi/BSK] NQSG: kernel G set outside the BSE G list')
 !
 ! q and G0 of every pair: k2 - k1 = q + G0 (qindx_B(k1,k2), as K_kernel reads it)
 allocate(qg(2,na,na))
 io_err=qindx_B_init(ID,ID_frag)
 if (io_err/=0) call error('[Chi/BSK] NQSG: cannot read the qindx_B database (ndb.kindx)')
 do i2=1,na
   do i1=1,na
     qg(:,i1,i2)=qindx_B_load(kv(i1),kc(i2),ID_frag)
   enddo
 enddo
 io_err=qindx_B_close(ID,ID_frag)
 if (any(qg(2,:,:)<1).or.any(qg(2,:,:)>qindx_B_max)) &
&  call error('[Chi/BSK] NQSG: a G0 of qindx_B outside 1..'//trim(intc(qindx_B_max)))
 !
 ! wavefunctions of the window at every IBZ k, FFT box for the G set shifted by every G0
 call WF_load(WF,BS_n_g_fxc,qindx_B_max,BS_bands,(/1,Xk%nibz/),space='R',title='-NQSG pairs')
 !
 X=(0._SP,0._SP)
 call live_timing('NQSG pair functions',max(1,na/max(n_threads,1)))
 !
 ! One collision per thread, as X_irredux
 !$omp parallel default(shared) private(isc,i1,i2,ig,iq_mark)
 call OPENMP_update(master_thread)
 call elemental_collision_alloc(isc,NG=BS_n_g_fxc,CPU_ONLY=.TRUE.,TITLE='NQSG')
 !$omp do schedule(dynamic)
 do i2=1,na
   do i1=1,na
     iq_mark=2
     if (kv(i1)==kc(i2)) iq_mark=1
     isc%is=(/bc(i2),Xk%sstar(kc(i2),1),Xk%sstar(kc(i2),2),1/)
     isc%os=(/bv(i1),Xk%sstar(kv(i1),1),Xk%sstar(kv(i1),2),1/)
     isc%qs=(/qg(2,i1,i2),iq_mark,idt_index/)
     call scatter_Bamp(isc)
     do ig=1,ns
       X(i1,i2,ig)=conjg(isc%rhotw(S(ig)))
     enddo
   enddo
   if (master_thread) call live_timing(steps=1)
 enddo
 !$omp end do
 call elemental_collision_free(isc)
 !$omp end parallel
 call live_timing()
 !
 call WF_free(WF)
 deallocate(qg)
 call timing('ChiExport NQSG pairs',OPR='stop')
 !
end subroutine K_Chi_cross_pairs
