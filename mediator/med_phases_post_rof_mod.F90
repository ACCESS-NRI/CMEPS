module med_phases_post_rof_mod

  ! Post rof phase, if appropriate, map initial rof->lnd, rof->ocn, rof->ice

  use NUOPC_Mediator        , only : NUOPC_MediatorGet
  use NUOPC                 , only : NUOPC_CompAttributeGet
  use ESMF                  , only : ESMF_Clock, ESMF_Time, ESMF_ClockIsCreated
  use ESMF                  , only : ESMF_ClockGet, ESMF_TimeGet, ESMF_ClockIsCreated
  use ESMF                  , only : ESMF_LogWrite, ESMF_LOGMSG_INFO, ESMF_SUCCESS, ESMF_LOGMSG_ERROR
  use ESMF                  , only : ESMF_GridComp, ESMF_GridCompGet, ESMF_VMGet
  use ESMF                  , only : ESMF_Mesh, ESMF_MESHLOC_ELEMENT, ESMF_TYPEKIND_R8
  use ESMF                  , only : ESMF_Field, ESMF_FieldCreate, ESMF_FieldGet
  use ESMF                  , only : ESMF_FieldBundle, ESMF_FieldBundleCreate
  use ESMF                  , only : ESMF_FieldBundleGet, ESMF_FieldBundleAdd
  use ESMF                  , only : ESMF_VM, ESMF_VMAllreduce, ESMF_REDUCE_SUM
  use med_kind_mod          , only : CX=>SHR_KIND_CX, CS=>SHR_KIND_CS, CL=>SHR_KIND_CL, R8=>SHR_KIND_R8
  use med_internalstate_mod , only : complnd, compocn, compice, comprof
  use med_internalstate_mod , only : InternalState, maintask, logunit
  use med_utils_mod         , only : chkerr    => med_utils_ChkErr
  use med_global_sums_mod   , only : med_global_sums
  use med_constants_mod     , only : dbug_flag => med_constants_dbug_flag
  use med_phases_history_mod, only : med_phases_history_write_comp
  use med_map_mod           , only : med_map_field_packed
  use med_methods_mod       , only : fldbun_copy => med_methods_FB_copy
  use med_methods_mod       , only : fldbun_getdata1d => med_methods_FB_getdata1d
  use med_methods_mod       , only : fldbun_getdata2d => med_methods_FB_getdata2d
  use med_methods_mod       , only : fldbun_getmesh   => med_methods_FB_getmesh
  use med_methods_mod       , only : med_methods_FB_check_wtracers
  use med_field_info_mod    , only : med_field_info_type, med_field_info_create_from_field
  use med_field_info_mod    , only : med_field_info_esmf_fieldcreate
  use med_methods_mod       , only : fldbun_getFldPtr => med_methods_FB_getFldPtr
  use med_methods_mod       , only : FB_fldchk        => med_methods_FB_FldChk
  use perf_mod              , only : t_startf, t_stopf
  use shr_log_mod           , only : shr_log_error


  implicit none
  private

  public  :: med_phases_post_rof_init, med_phases_post_rof_spread_rofi_field_bundle
  public  :: med_phases_post_rof
  private :: med_phases_post_rof_create_rof_field_bundle
  private :: med_phases_post_rof_remove_negative_runoff

  ! A local FieldBundle to hold a copy of rof fields, so that when we modify them, we
  ! aren't modifying the import fields in-place.
  type(ESMF_FieldBundle) :: FBrof_r
  integer :: num_rof_fields
  character(len=CS), allocatable :: rof_field_names(:)

  ! A local FieldBundle to store the distribution(s) pattern for runoff.
  type(ESMF_FieldBundle) :: FBrof_pattern

  logical :: remove_negative_runoff_lnd_liq
  logical :: remove_negative_runoff_lnd_ice
  logical :: remove_negative_runoff_glc
  logical :: spread_rofi_nh, spread_rofi_sh

  character(len=9), parameter :: fields_to_remove_negative_runoff_lnd_liq(2) = &
       ['Forr_rofl', &
        'Forr_rofs']
  character(len=9), parameter :: fields_to_remove_negative_runoff_lnd_ice(1) = &
       ['Forr_rofi']
  character(len=13), parameter :: fields_to_remove_negative_runoff_glc(2) = &
       ['Forr_rofl_glc', &
        'Forr_rofi_glc']
  character(len=9), parameter :: fields_to_spread_runoff(1) = &
       ['Forr_rofi']

  character(*) , parameter :: u_FILE_u = &
       __FILE__

!================================================================================================
contains
!================================================================================================

  subroutine med_phases_post_rof_init(gcomp, rc)

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    character(CL) :: cvalue
    logical       :: isPresent, isSet
    integer             :: n

    character(len=*), parameter :: subname='(med_phases_post_rof_init)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    call med_phases_post_rof_create_rof_field_bundle(gcomp, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_lnd_liq', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_lnd_liq
    else
      remove_negative_runoff_lnd_liq = .false.
    end if

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_lnd_ice', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_lnd_ice
    else
      remove_negative_runoff_lnd_ice = .false.
    end if

    call NUOPC_CompAttributeGet(gcomp, name='remove_negative_runoff_glc', value=cvalue, isPresent=isPresent, isSet=isSet, rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return
    if (isPresent .and. isSet) then
      read(cvalue,*) remove_negative_runoff_glc
    else
      remove_negative_runoff_glc = .false.
    end if

    if (maintask) then
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_lnd_liq = ', remove_negative_runoff_lnd_liq
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_lnd_ice = ', remove_negative_runoff_lnd_ice
      write(logunit,'(a,l7)') trim(subname)//' remove_negative_runoff_glc     = ', remove_negative_runoff_glc
    end if


    if (dbug_flag > 20) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)
  end subroutine med_phases_post_rof_init

  !================================================================================================
  subroutine med_phases_post_rof(gcomp, rc)
    !---------------------------------------------------------------
    ! Post runoff phase

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    type(ESMF_Clock)    :: dClock
    integer             :: n
    logical             :: exists
    character(len=*), parameter :: subname='(med_phases_post_rof)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Check water tracers (if there are no water tracers or these checks aren't enabled,
    ! this will return without doing anything)
    call med_methods_FB_check_wtracers(is_local%wrap%FBImp(comprof,comprof), rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    do n = 1, num_rof_fields
      call fldbun_copy(FBrof_r, is_local%wrap%FBImp(comprof,comprof), rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end do

    if (remove_negative_runoff_lnd_liq) then
      do n = 1, size(fields_to_remove_negative_runoff_lnd_liq)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_lnd_liq(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_lnd_liq(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if
    if (remove_negative_runoff_lnd_ice) then
      do n = 1, size(fields_to_remove_negative_runoff_lnd_ice)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_lnd_ice(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_lnd_ice(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if
    if (remove_negative_runoff_glc) then
      do n = 1, size(fields_to_remove_negative_runoff_glc)
        call ESMF_FieldBundleGet(FBrof_r, fieldName=trim(fields_to_remove_negative_runoff_glc(n)), isPresent=exists, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) return
        if (exists) then
          call med_phases_post_rof_remove_negative_runoff(gcomp, fields_to_remove_negative_runoff_glc(n), rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        end if
      end do
    end if

    ! map rof to lnd
    if (is_local%wrap%med_coupling_active(comprof,complnd)) then
       call t_startf('MED:'//trim(subname)//' map_rof2lnd')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,complnd), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,complnd,:), &
            packed_data=is_local%wrap%packed_data(comprof,complnd,:), &
            routehandles=is_local%wrap%RH(comprof,complnd,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2lnd')
    end if
    ! map rof to ocn
    if (is_local%wrap%med_coupling_active(comprof,compocn)) then
       call t_startf('MED:'//trim(subname)//' map_rof2ocn')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,compocn), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,compocn,:), &
            packed_data=is_local%wrap%packed_data(comprof,compocn,:), &
            routehandles=is_local%wrap%RH(comprof,compocn,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2ocn')
    end if
    ! map rof to ice
    if (is_local%wrap%med_coupling_active(comprof,compice)) then
       call t_startf('MED:'//trim(subname)//' map_rof2ice')
       call med_map_field_packed( &
            FBSrc=FBrof_r, &
            FBDst=is_local%wrap%FBImp(comprof,compice), &
            FBFracSrc=is_local%wrap%FBFrac(comprof), &
            field_normOne=is_local%wrap%field_normOne(comprof,compice,:), &
            packed_data=is_local%wrap%packed_data(comprof,compice,:), &
            routehandles=is_local%wrap%RH(comprof,compice,:), rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
       call t_stopf('MED:'//trim(subname)//' map_rof2ice')
    end if

    call med_phases_post_rof_spread_rofi_field_bundle( &
         gcomp, fields_to_spread_runoff, &
         FBrof_r, &
         is_local%wrap%FBImp(comprof,compocn), &
         comprof, compocn, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Write rof inst, avg or aux if requested in mediator attributes
    call NUOPC_MediatorGet(gcomp, driverClock=dClock, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    if (ESMF_ClockIsCreated(dclock)) then
       call med_phases_history_write_comp(gcomp, comprof, rc=rc)
       if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end if

    if (dbug_flag > 20) then
       call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof

  !================================================================================================
  subroutine med_phases_post_rof_create_rof_field_bundle(gcomp, rc)
    !---------------------------------------------------------------
    ! Create FBrof_r

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    integer :: n
    type(ESMF_Mesh)  :: mesh
    type(ESMF_Field) :: field_template
    type(ESMF_Field) :: field
    type(med_field_info_type) :: field_info
    integer, parameter :: dbug_threshold = 20 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_create_rof_field_bundle)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call fldbun_getmesh(is_local%wrap%FBImp(comprof,comprof), mesh, rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), fieldCount=num_rof_fields, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    allocate(rof_field_names(num_rof_fields))
    call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), fieldNameList=rof_field_names, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Note that, for simplicity, we'll add all rof fields to this local FieldBundle, even
    ! though we only need to modify a subset of the fields.
    FBrof_r = ESMF_FieldBundleCreate(name='FBrof_r', rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    do n = 1, num_rof_fields
      ! Add a Field to FBrof_r that matches the equivalent Field in
      ! is_local%wrap%FBImp(comprof,comprof), particularly in terms of the sizes of any
      ! ungridded dimensions.
      call ESMF_FieldBundleGet(is_local%wrap%FBImp(comprof,comprof), &
           fieldName=rof_field_names(n), &
           field=field_template, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      field_info = med_field_info_create_from_field( &
           field=field_template, &
           name=rof_field_names(n), &
           rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call med_field_info_esmf_fieldcreate(field_info=field_info, &
           mesh=mesh, meshloc=ESMF_MESHLOC_ELEMENT, field=field, rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call ESMF_FieldBundleAdd(FBrof_r, (/field/), rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end do

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_create_rof_field_bundle

  !================================================================================================
  subroutine med_phases_post_rof_remove_negative_runoff(gcomp, field_name, rc)
    !---------------------------------------------------------------
    ! For one runoff field, remove negative runoff by downweighting all positive runoff to
    ! spread the negative runoff globally.

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    character(len=*), intent(in) :: field_name  ! name of runoff flux field to process
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    real(r8), pointer   :: runoff_flux(:)  ! temporary 1d pointer
    real(r8), pointer   :: areas(:)
    ! The local_* variables below hold per-grid-cell contributions to the corresponding global
    ! sums. These are kept per grid cell, rather than being summed up locally here, so that the
    ! global sums can be computed in a manner that is independent of processor count if bfbflag
    ! is set.
    real(r8), allocatable :: local_positive(:), local_negative(:)
    real(r8)            :: global_positive, global_negative
    real(r8)            :: global_sum
    real(r8)            :: multiplier
    real(r8), allocatable :: local_positive_final(:), local_negative_final(:)
    real(r8)            :: global_positive_final, global_negative_final
    real(r8)            :: global_sum_final
    integer :: n

    integer, parameter :: dbug_threshold = 20 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_remove_negative_runoff)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Note that we don't use rof fractions in the global sum. This is consistent with the
    ! global budget calculations in med_diag_mod and is because the rof fractions are 1
    ! everywhere.
    areas => is_local%wrap%mesh_info(comprof)%areas

    call fldbun_getdata1d(FBrof_r, trim(field_name), runoff_flux, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    allocate(local_positive(size(runoff_flux)))
    allocate(local_negative(size(runoff_flux)))
    local_positive(:) = 0.0_r8
    local_negative(:) = 0.0_r8
    do n = 1, size(runoff_flux)
      if (runoff_flux(n) >= 0.0_r8) then
        local_positive(n) = areas(n) * runoff_flux(n)
      else
        local_negative(n) = areas(n) * runoff_flux(n)
      end if
    end do

    call med_global_sums(gcomp, local_positive, global_positive, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    call med_global_sums(gcomp, local_negative, global_negative, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    deallocate(local_positive)
    deallocate(local_negative)
    global_sum = global_positive + global_negative
    if (maintask .and. dbug_flag > dbug_threshold) then
      write(logunit,'(a)') subname//' Before correction: '//trim(field_name)
      write(logunit,'(a,e27.17)') subname//' global_positive = ', global_positive
      write(logunit,'(a,e27.17)') subname//' global_negative = ', global_negative
      write(logunit,'(a,e27.17)') subname//' global_sum      = ', global_sum
    end if

    if (global_sum > 0.0_r8) then
      ! There is enough positive runoff to absorb all of the negative runoff; so set
      ! negative runoff to 0 and downweight positive runoff to conserve.
      multiplier = global_sum/global_positive
      do n = 1, size(runoff_flux)
        if (runoff_flux(n) > 0.0_r8) then
          runoff_flux(n) = runoff_flux(n) * multiplier
        else
          runoff_flux(n) = 0.0_r8
        end if
      end do
    else if (global_sum < 0.0_r8) then
      ! There is more negative than positive runoff. Hopefully this happens rarely, if
      ! ever; so set positive runoff to 0 and downweight negative runoff to minimize
      ! negative runoff and conserve.
      multiplier = global_sum/global_negative
      do n = 1, size(runoff_flux)
        if (runoff_flux(n) < 0.0_r8) then
          runoff_flux(n) = runoff_flux(n) * multiplier
        else
          runoff_flux(n) = 0.0_r8
        end if
      end do
    else
      ! global_sum == 0 - i.e., positive and negative exactly balance (very rare, unless
      ! the fluxes are already 0 everywhere!); set all fluxes to 0 in this case.
      do n = 1, size(runoff_flux)
        runoff_flux(n) = 0.0_r8
      end do
    end if

    if (dbug_flag > dbug_threshold) then
      ! Recompute positives, negatives and total sum for output diagnostic purposes
      allocate(local_positive_final(size(runoff_flux)))
      allocate(local_negative_final(size(runoff_flux)))
      local_positive_final(:) = 0.0_r8
      local_negative_final(:) = 0.0_r8
      do n = 1, size(runoff_flux)
        if (runoff_flux(n) >= 0.0_r8) then
          local_positive_final(n) = areas(n) * runoff_flux(n)
        else
          local_negative_final(n) = areas(n) * runoff_flux(n)
        end if
      end do
      call med_global_sums(gcomp, local_positive_final, global_positive_final, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      call med_global_sums(gcomp, local_negative_final, global_negative_final, rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
      deallocate(local_positive_final)
      deallocate(local_negative_final)
      global_sum_final = global_positive_final + global_negative_final
      if (maintask) then
        write(logunit,'(a)') subname//' After correction: '//trim(field_name)
        write(logunit,'(a,e27.17)') subname//' global_positive_final = ', global_positive_final
        write(logunit,'(a,e27.17)') subname//' global_negative_final = ', global_negative_final
        write(logunit,'(a,e27.17)') subname//' global_sum_final      = ', global_sum_final
      end if
    end if

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_remove_negative_runoff

  subroutine med_phases_post_rof_init_rof_spread_rofi(gcomp, fields_to_spread_runoff, rofi_spread, dst_comp, rc)
    !---------------------------------------------------------------
    use med_io_mod       , only : med_io_read
    use shr_reprosum_mod , only : shr_reprosum_calc

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    character(len=*), intent(in) :: fields_to_spread_runoff(:)
    character(len=CL), intent(inout) :: rofi_spread
    integer, intent(in) :: dst_comp ! the component mesh the field is being spread on
    integer, intent(out) :: rc


    type(ESMF_Mesh)     :: mesh_l
    type(InternalState) :: is_local
    type(ESMF_VM)       :: vm
    type(ESMF_field) :: field_l                ! climatology, 12 months
    real(r8), pointer   :: areas(:), lats(:)
    real(r8), pointer   :: rof2ocn_spread(:,:)
    real(r8), allocatable:: rof2ocn_a_weight(:,:)
    real(r8)            :: global_sum(2) ! Antarctic, Greenland (frozen) runoff
    integer :: n, i, month, comm

    integer, parameter :: dbug_threshold = 0 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_init_rof_spread_rofi)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    nullify(is_local%wrap)

    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! Get the MPI communicator from the VM
    call ESMF_VMGet(vm, mpiCommunicator=comm, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! -------------------------------
    ! Create module fields on rof mesh
    ! -------------------------------

    call fldbun_getmesh(is_local%wrap%FBImp(dst_comp,dst_comp), mesh_l, rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    FBrof_pattern = ESMF_FieldBundleCreate(name='FBrof_pattern', rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! To-do: and support annual/monthly/daily patterns ?
    ! for now, assume monthly

    ! create field for each field_to_spread
    do n = 1, size(fields_to_spread_runoff)
      field_l = ESMF_FieldCreate(mesh_l, ESMF_TYPEKIND_R8, name=trim(fields_to_spread_runoff(n)), meshloc=ESMF_MESHLOC_ELEMENT, &
          ungriddedLBound=(/1/), ungriddedUBound=(/12/), rc=rc)
      if (chkerr(rc,__LINE__,u_FILE_u)) return
      call ESMF_FieldBundleAdd(FBrof_pattern, (/field_l/), rc=rc)
      if (ChkErr(rc,__LINE__,u_FILE_u)) return
    end do

    ! read spreading from file
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": trying to read rof2ocn_spread from file", ESMF_LOGMSG_INFO)
    endif
    call med_io_read(rofi_spread, vm, FBrof_pattern, pre='pattern', ungridded_nc=.true.,  rc=rc)
    if (chkerr(rc,__LINE__,u_FILE_u)) return

    areas => is_local%wrap%mesh_info(dst_comp)%areas
    lats => is_local%wrap%mesh_info(dst_comp)%lats

    allocate(rof2ocn_a_weight(size(areas),2))

    ! normalise each month in each hemisphere of the spreading pattern
    do n = 1, size(fields_to_spread_runoff)

      call fldbun_getFldPtr(FBrof_pattern, trim(fields_to_spread_runoff(n)), &
            fldptr2=rof2ocn_spread, rc=rc)
      if (chkerr(rc,__LINE__,u_FILE_u)) then
        call ESMF_LogWrite(trim(subname)//": rof2ocn_spread not retrieved", ESMF_LOGMSG_ERROR)
        return
      endif

      do month = 1, 12
        ! calculate sum of spreading 
        rof2ocn_a_weight = 0.0_r8
        do i = 1, size(areas)
          if (lats(i) < 0.0_r8) then
            rof2ocn_a_weight(i,1) = areas(i) * rof2ocn_spread(i,month)
          else
            rof2ocn_a_weight(i,2) = areas(i) * rof2ocn_spread(i,month)
          end if
        end do

        ! global sum of field (in each hemisphere) to use for normalisation
        call shr_reprosum_calc(rof2ocn_a_weight, global_sum, size(areas), size(areas), 2, &
                               commid=comm)

        if (global_sum(1) < (100.0_r8 * tiny(1.0_r8))) then
          if (maintask) write(logunit,*) trim(subname)//": In rof2ocn_spread file, "//&
            "Southern hemisphere sum is zero, or negative. Month = ",month, 'global_sum = ',global_sum(1)
          spread_rofi_sh = .false.
        endif
        if (global_sum(2) < (100.0_r8 * tiny(1.0_r8))) then
          if (maintask) write(logunit,*) trim(subname)//": In rof2ocn_spread file, "//&
            "Northern hemisphere sum is zero, or negative. Month = ",month, 'global_sum = ',global_sum(2)
          spread_rofi_nh = .false.
        endif

        ! adjust correction so that it's sums to 1 in each hemisphere
        if (spread_rofi_sh) then
          do i = 1, size(areas)
            if (lats(i) < 0.0_r8) then
              rof2ocn_spread(i,month) = rof2ocn_spread(i,month) / global_sum(1)
            end if
          end do
        end if
        if (spread_rofi_nh) then
          do i = 1, size(areas)
            if (lats(i) >= 0.0_r8) then
              rof2ocn_spread(i,month) = rof2ocn_spread(i,month) / global_sum(2)
            end if
          end do
        end if

      enddo ! month

      if ( .not. (spread_rofi_nh .or. spread_rofi_sh)) then
          call shr_log_error(string=trim(subname)//": error in rof2ocn_spread file, "//&
            "sum in each hemispheres is zero, or negative", line=__LINE__,file=u_FILE_u, rc=rc)
          return
        endif

    enddo

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_init_rof_spread_rofi

  subroutine med_phases_post_rof_spread_rofi(&
    gcomp, field_name, &
    field_bundle_src, field_bundle_dst, src_comp, dst_comp, rc&
  )
    !---------------------------------------------------------------
    ! For one runoff field, spread runoff according to the pattern prescribed in spread_rofi_weights.
    use shr_reprosum_mod , only : shr_reprosum_calc

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    character(len=*), intent(in) :: field_name  ! name of runoff flux field to process
    type(ESMF_FieldBundle) :: field_bundle_src
    type(ESMF_FieldBundle) :: field_bundle_dst
    integer, intent(in) :: src_comp ! the component mesh the field being spread is from
    integer, intent(in) :: dst_comp ! the component mesh the field is being spread on
    integer, intent(out) :: rc

    ! local variables
    type(InternalState) :: is_local
    type(ESMF_VM)       :: vm
    type(ESMF_Clock)    :: clock
    type(ESMF_Time)     :: currTime
    real(r8), pointer   :: runoff_flux_src(:)   ! temporary 1d pointer
    real(r8), pointer   :: runoff_flux_dst(:)   ! temporary 1d pointer
    real(r8), pointer   :: rof2ocn_spread(:,:)
    real(r8), allocatable:: rof2ocn_a_weight(:,:)
    real(r8), pointer   :: src_areas(:), dst_areas(:), src_lats(:), dst_lats(:)
    real(r8)            :: global_sum(2) !Antarctic,Greenland (frozen) runoff
    integer :: n, mm, comm

    integer, parameter :: dbug_threshold = 20 ! threshold for writing debug information in this subroutine
    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_spread_rofi)'
    !---------------------------------------

    rc = ESMF_SUCCESS

    call t_startf('MED:'//subname)
    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": called", ESMF_LOGMSG_INFO)
    end if

    !get the month of year
    call ESMF_GridCompGet(gcomp, clock=clock, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    call ESMF_ClockGet(clock, currTime=currTime, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    call ESMF_TimeGet(currTime, mm=mm, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    nullify(is_local%wrap)
    call ESMF_GridCompGetInternalState(gcomp, is_local, rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    src_areas => is_local%wrap%mesh_info(src_comp)%areas
    src_lats => is_local%wrap%mesh_info(src_comp)%lats

    dst_areas => is_local%wrap%mesh_info(dst_comp)%areas
    dst_lats => is_local%wrap%mesh_info(dst_comp)%lats

    call fldbun_getdata1d(field_bundle_src, trim(field_name), runoff_flux_src, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    call fldbun_getdata1d(field_bundle_dst, trim(field_name), runoff_flux_dst, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    allocate(rof2ocn_a_weight(size(runoff_flux_src),2))

    rof2ocn_a_weight = 0.0_r8
    if (spread_rofi_sh) then
      do n = 1, size(runoff_flux_src)
        if (src_lats(n) < 0.0_r8) then
          rof2ocn_a_weight(n,1) = src_areas(n) * runoff_flux_src(n)
        end if
      end do
    end if
    if (spread_rofi_nh) then
      do n = 1, size(runoff_flux_src)
        if (src_lats(n) >= 0.0_r8) then
          rof2ocn_a_weight(n,2) = src_areas(n) * runoff_flux_src(n)
        end if
      end do
    end if

    ! Get the MPI communicator from the VM
    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return
    call ESMF_VMGet(vm, mpiCommunicator=comm, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! do the global sum (in each hemisphere) of this field
    call shr_reprosum_calc(rof2ocn_a_weight, global_sum, size(runoff_flux_src), size(runoff_flux_src), 2, &
                        commid=comm)

    if (maintask .and. dbug_flag > dbug_threshold) then
      write(logunit,'(a)') subname//' Before correction: '//trim(field_name)
      write(logunit,'(a,e27.17)') subname//' global_sh = ', global_sum(1)
      write(logunit,'(a,e27.17)') subname//' global_nh = ', global_sum(2)
    end if

    !get from fieldbundle
    call fldbun_getdata2d(FBrof_pattern, trim(field_name), rof2ocn_spread, rc=rc)
    if (ChkErr(rc,__LINE__,u_FILE_u)) return

    ! spread runoff by the saved pattern for the model month
    if (spread_rofi_sh) then
      do n = 1, size(runoff_flux_dst)
        if (dst_lats(n) < 0.0_r8) then
            runoff_flux_dst(n) = rof2ocn_spread(n,mm) * global_sum(1)
        end if
      end do
    end if

    if (spread_rofi_nh) then
      do n = 1, size(runoff_flux_dst)
        if (dst_lats(n) >= 0.0_r8) then
            runoff_flux_dst(n) = rof2ocn_spread(n,mm) * global_sum(2)
        end if
      end do
    end if

    deallocate(rof2ocn_a_weight)

    if (dbug_flag > dbug_threshold) then
      ! calculate the new global sum (after correction), difference should be equal to 0
      allocate(rof2ocn_a_weight(size(runoff_flux_dst),2))
      rof2ocn_a_weight = 0.0_r8
      if (spread_rofi_sh) then
        do n = 1, size(runoff_flux_dst)
          if (dst_lats(n) < 0.0_r8) then
            rof2ocn_a_weight(n,1) = dst_areas(n) * runoff_flux_dst(n)
          end if
        end do
      end if

      if (spread_rofi_nh) then
        do n = 1, size(runoff_flux_dst)
          if (dst_lats(n) >= 0.0_r8) then
            rof2ocn_a_weight(n,2) = dst_areas(n) * runoff_flux_dst(n)
          end if
        end do
      end if

      call shr_reprosum_calc(rof2ocn_a_weight, global_sum, size(runoff_flux_dst), size(runoff_flux_dst), 2, &
                    commid=comm)
      if (maintask) then
          write(logunit,'(a)') subname//' After correction: '//trim(field_name)
          write(logunit,'(a,e27.17)') subname//' global_sh = ', global_sum(1)
          write(logunit,'(a,e27.17)') subname//' global_nh = ', global_sum(2)
      end if
    end if

    if (dbug_flag > dbug_threshold) then
      call ESMF_LogWrite(trim(subname)//": done", ESMF_LOGMSG_INFO)
    end if
    call t_stopf('MED:'//subname)

  end subroutine med_phases_post_rof_spread_rofi

  subroutine med_phases_post_rof_spread_rofi_field_bundle(&
    gcomp, fields_to_spread_runoff,&
    field_bundle_src, field_bundle_dst, src_comp, dst_comp, rc&
  )

    !---------------------------------------------------------------
    ! For a list of runoff fields, spread runoff according to the patterns prescribed in spread_rofi_weights.
    use shr_reprosum_mod , only : shr_reprosum_calc

    ! input/output variables
    type(ESMF_GridComp)  :: gcomp
    character(len=*), intent(in) :: fields_to_spread_runoff(:)
    type(ESMF_FieldBundle) :: field_bundle_src, field_bundle_dst
    integer, intent(in) :: src_comp ! the component mesh the field being spread is from
    integer, intent(in) :: dst_comp ! the component mesh the field is being spread on
    integer, intent(out) :: rc

    ! local variables
    character(len=CL) :: rofi_spread
    integer :: n
    logical :: isPresent, isSet
    logical :: spreading_initialized = .false.

    character(len=*), parameter :: subname='(med_phases_post_rof_mod: med_phases_post_rof_spread_rofi_field_bundle)'
    !---------------------------------------

    ! unclear why this can't be in med_phases_post_rof_init, possibly pio not initialised
    if (.not. spreading_initialized) then
        call NUOPC_CompAttributeGet(gcomp, name='rof2ocn_ice_spread', value=rofi_spread, isPresent=isPresent, isSet=isSet, rc=rc)
        if (isPresent .and. isSet) then
          call shr_log_error(string=trim(subname)//"rof2ocn_ice_spread is deprecated, please use rofi_spread instead in nuopc.runconfig", &
                  line=__LINE__,file=u_FILE_u, rc=rc)
          return
        end if

        call NUOPC_CompAttributeGet(gcomp, name='rofi_spread', value=rofi_spread, isPresent=isPresent, isSet=isSet, rc=rc)
        if (chkerr(rc,__LINE__,u_FILE_u)) return
        if (isPresent .and. isSet) then
          spread_rofi_nh = .true.
          spread_rofi_sh = .true.
          call med_phases_post_rof_init_rof_spread_rofi(gcomp, fields_to_spread_runoff, rofi_spread, dst_comp, rc)
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        else
          spread_rofi_nh = .false.
          spread_rofi_sh = .false.
        end if

        spreading_initialized = .true.
        if (maintask) then
          write(logunit,'(a,l7)') trim(subname)//' spread_rofi_Greenland = ', spread_rofi_nh
          write(logunit,'(a,l7)') trim(subname)//' spread_rofi_Antarctic = ', spread_rofi_sh
          if (spread_rofi_nh .or. spread_rofi_sh) write(logunit,'(a)') trim(subname)//' rofi_spread = '//trim(rofi_spread)
        end if
    endif

    if (spread_rofi_nh .or. spread_rofi_sh) then
      do n = 1, size(fields_to_spread_runoff)
        call ESMF_FieldBundleGet(field_bundle_src, fieldName=trim(fields_to_spread_runoff(n)), isPresent=isPresent, rc=rc)
        if (ChkErr(rc,__LINE__,u_FILE_u)) then
          call shr_log_error(string=trim(subname)//" Error getting field: "//trim(fields_to_spread_runoff(n)), line=__LINE__,file=u_FILE_u, rc=rc)
          return
        end if
        if (isPresent) then
          call med_phases_post_rof_spread_rofi(&
            gcomp, fields_to_spread_runoff(n),&
            field_bundle_src, field_bundle_dst, src_comp, dst_comp, rc&
          )
          if (ChkErr(rc,__LINE__,u_FILE_u)) return
        else
          call shr_log_error(string=trim(subname)//" Runoff field to spread: "//trim(fields_to_spread_runoff(n))//" does not exist", line=__LINE__,file=u_FILE_u, rc=rc)
          return
        end if
      end do
    end if

  end subroutine med_phases_post_rof_spread_rofi_field_bundle

end module med_phases_post_rof_mod
