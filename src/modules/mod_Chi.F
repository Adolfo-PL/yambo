!
! License-Identifier: GPL
!
! Copyright (C) 2026 Adolfo Partida
!
! Authors: Adolfo Partida, with AI assistance (Claude Code)
!
module Chi_m
 !
 ! The exchange-correlation kernel exported from a BSE (BSEChiOut, K_Chi_export) and read
 ! back by the Casida run (BSKmod="CHI", K_kernel; BSEChiDyn, K_Chi_dynamic): ndb.Chi.
 !
 !   chi0(q,G,G';w)  reference bubble: of the BSE transition energies ("exc", "nqs",
 !                   "nqs-res"; QP when the BSE had QP corrections) or KS ("full")
 !   P   (q,G,G';w)  irreducible response of the BSE, P^-1 = chib^-1 + vbar (v with
 !                   Lkind= "full"), chib the G-resolved response of the BSE matrix
 !   fxc (q,G,G';w)  = chi0^-1 - P^-1 (static "nqs": the kernel whose Casida matrix is the
 !                   W part of the BSE)
 !
 ! Yambo's normalization and vertex convention: sum over transitions normalized by
 ! 1/(N_kbz V_cell), rho^*(G) rho(G') in the residual. At q=0 the head and wings use the
 ! dipole limit at q0 (BSS_q0), stored in the database. The stored fxc is the bare
 ! (unsymmetrized) G-space kernel in Hartree atomic units. The first frequency is z = 0.
 !
 use pars,        ONLY:SP,DP,schlen
 use descriptors, ONLY:IO_desc
 !
#include<y_memory.h>
 !
 type(IO_desc)     :: Chi_desc
 !
 logical           :: Chi_QP_applied  =.FALSE.
 ! Optical q->0 direction and numerical norm used for the density head.  These
 ! must be retained with fxc because its head and wings scale with that norm.
 real(SP)          :: Chi_optical_q0(3)=0._SP
 logical           :: Chi_optical_q0_known=.FALSE.
 integer           :: Chi_ng          =0
 integer           :: Chi_n_freqs     =0
 character(schlen) :: Chi_QP_action   ="none"
 character(schlen) :: Chi_convention  =""
 ! Kernel reference: "BSE-EXC" (bubble of the BSE energies) or "BSE-KS" (KS bubble).
 ! Chi_G_db marks an export with BSEGinplane. On disk as CHI_G_MODE and CHI_G_DB.
 character(schlen) :: Chi_G_mode="BSE-EXC",Chi_G_db=""
 ! ChiRcondMin: smallest reciprocal condition number accepted for the inverted responses
 real(SP)          :: Chi_rcond_floor=1.E-12_SP
 real(SP), allocatable :: Chi_rcond(:,:)
 !
 ! Per q-point (IBZ)
 !
 complex(SP), allocatable :: Chi_freqs(:)      ! (n_freqs)
 complex(SP), allocatable :: Chi_0(:,:,:)      ! chi0 (ng,ng,n_freqs)
 complex(SP), allocatable :: Chi_P(:,:,:)      ! P    (ng,ng,n_freqs)
 complex(SP), allocatable :: Chi_fxc(:,:,:)    ! fxc  (ng,ng,n_freqs)
 !
 ! Frequency-dependent Casida (BSKmod="CHI", BSEChiDyn). K_kernel leaves fxc out of the
 ! BSE matrix and keeps the transition vertices instead; K_Chi_dynamic projects fxc(w)
 ! at every BSE frequency. Index t is the resonant transition (BS_mat row/column t).
 !   Chi_dyn_V(:,t,1) excitation vertex    (O_tddft_R, mode "R")
 !   Chi_dyn_V(:,t,2) vertex of BS_mat row/column N+t: with the anti-resonant blocks
 !                    derived from the resonant ones (q=0) the de-excitation vertex of
 !                    transition t (mode "C"); with explicit anti-resonant transitions
 !                    (finite q) the vertex of anti-resonant transition t (mode "R")
 !   Chi_dyn_s(t)     sqrt of the transition occupation factor
 !   Chi_dyn_filled(t,1:2) vertex collected for row t / N+t
 !   Chi_dyn_c        Co/(4 pi) of K_kernel
 complex(DP), allocatable :: Chi_dyn_V(:,:,:)
 real(DP),    allocatable :: Chi_dyn_s(:)
 logical,     allocatable :: Chi_dyn_filled(:,:)
 real(DP)                 :: Chi_dyn_c=0._DP
 !
 ! Occupations of the BSE levels behind a BSEChiOut export: Ken%f on the BSE bands, every
 ! IBZ k and spin, the full / partly filled bands and the temperature. The exact kernel
 ! holds only with these occupations, so the Casida run (BSKmod="CHI") checks them.
 ! Chi_occ_E: the band energies of the bubble the kernel is measured from, on the same
 ! bands, k and spins (QP for "exc"/"nqs"/"nqs-res", KS for "full"), checked in the same way.
 real(SP), allocatable    :: Chi_occupations(:,:,:),Chi_occ_E(:,:,:)
 integer                  :: Chi_occ_bands(2)=0,Chi_occ_nk=0,Chi_occ_nsp=0,Chi_occ_nbf=0,Chi_occ_nbm=0
 real(SP)                 :: Chi_occ_Tel=0._SP
 ! Resonant transitions of the exporting BSE at this q (window, bands, k): -1 if not stored
 integer                  :: Chi_n_trans=-1
 ! Serial of a BSEChiOut export, in the header and in each q fragment: a fragment from another
 ! export (a manual copy into a used directory) has another one. 0 if not stored
 integer                  :: Chi_serial=0,Chi_serial_frag=0
 !
 contains
   !
   subroutine Chi_alloc(ng,nw)
     integer, intent(in) :: ng,nw
     call Chi_free()
     YAMBO_ALLOC(Chi_freqs,(nw))
     YAMBO_ALLOC(Chi_0,(ng,ng,nw))
     YAMBO_ALLOC(Chi_P,(ng,ng,nw))
     YAMBO_ALLOC(Chi_fxc,(ng,ng,nw))
     YAMBO_ALLOC(Chi_rcond,(2,nw))
   end subroutine Chi_alloc
   !
   subroutine Chi_free()
     YAMBO_FREE(Chi_freqs)
     YAMBO_FREE(Chi_0)
     YAMBO_FREE(Chi_P)
     YAMBO_FREE(Chi_fxc)
     YAMBO_FREE(Chi_rcond)
   end subroutine Chi_free
   subroutine Chi_occ_alloc(with_E)
     logical, intent(in), optional :: with_E
     call Chi_occ_free(.FALSE.)
     YAMBO_ALLOC(Chi_occupations,(Chi_occ_bands(2)-Chi_occ_bands(1)+1,Chi_occ_nk,Chi_occ_nsp))
     if (.not.present(with_E)) return
     if (with_E) then
       YAMBO_ALLOC(Chi_occ_E,(Chi_occ_bands(2)-Chi_occ_bands(1)+1,Chi_occ_nk,Chi_occ_nsp))
     endif
   end subroutine Chi_occ_alloc
   !
   subroutine Chi_occ_free(reset)
     logical, intent(in) :: reset
     YAMBO_FREE(Chi_occupations)
     YAMBO_FREE(Chi_occ_E)
     if (.not.reset) return
     Chi_occ_bands=0
     Chi_occ_nk=0
     Chi_occ_nsp=0
     Chi_occ_nbf=0
     Chi_occ_nbm=0
     Chi_occ_Tel=0._SP
   end subroutine Chi_occ_free
   !
   subroutine Chi_dyn_free()
     if (allocated(Chi_dyn_V)) deallocate(Chi_dyn_V)
     if (allocated(Chi_dyn_s)) deallocate(Chi_dyn_s)
     if (allocated(Chi_dyn_filled)) deallocate(Chi_dyn_filled)
     Chi_dyn_c=0._DP
   end subroutine Chi_dyn_free
   !
end module Chi_m
