module mod_water_network
use mod_utility, only: rk, itoa, pause_and_stop
use mod_logger, only: loge, logw, logi
use mod_cell, only: cell_information
implicit none
private
public :: water_source_info, link_info, irrigation_unit_info, build_irrigation_units, &
        & find_parallelization_order, compute_irrigation_supply

type water_source_info
    integer :: id
    real(rk), allocatable :: discharge(:) ! m3/s
    logical :: is_monitored ! Monitored sources have measured discharge data.
    logical :: is_private   ! Private sources only supply one irrigation unit.
end type water_source_info

type link_info
    integer :: source_id
    integer :: iu_id
    real(rk) :: share
    real(rk) :: efficiency
end type link_info

type irrigation_unit_info
    integer :: id
    integer, allocatable :: cell_ids(:)       ! list of the cells that belong to this irrigation unit
    integer, allocatable :: sources_ids(:)    ! list of the water sources that supply this irrigation unit
    integer, allocatable :: upstream_ius(:)   ! IUs that can pass runoff to this irrigation unit
    integer, allocatable :: downstream_ius(:) ! IUs that can receive runoff from this irrigation unit
end type irrigation_unit_info

contains

subroutine build_irrigation_units(cells, irr_units)
    type(cell_information), intent(in) :: cells(:)
    type(irrigation_unit_info), allocatable, intent(out) :: irr_units(:)

    integer, allocatable :: iu_ids(:), cell_counts(:), fill_counts(:)
    integer :: c, iu_idx, n_ius

    allocate(iu_ids(size(cells)))
    n_ius = 0

    do c = 1, size(cells)
        iu_idx = find_id_index(iu_ids(1:n_ius), cells(c)%iu_id)
        if (iu_idx == 0) then
            n_ius = n_ius + 1
            iu_ids(n_ius) = cells(c)%iu_id
        end if
    end do

    allocate(irr_units(n_ius))
    allocate(cell_counts(n_ius)); cell_counts = 0
    allocate(fill_counts(n_ius)); fill_counts = 0

    do c = 1, size(cells)
        iu_idx = find_id_index(iu_ids(1:n_ius), cells(c)%iu_id)
        cell_counts(iu_idx) = cell_counts(iu_idx) + 1
    end do

    do iu_idx = 1, n_ius
        irr_units(iu_idx)%id = iu_ids(iu_idx)
        allocate(irr_units(iu_idx)%cell_ids(cell_counts(iu_idx)))
        allocate(irr_units(iu_idx)%sources_ids(0))
        allocate(irr_units(iu_idx)%upstream_ius(0))
        allocate(irr_units(iu_idx)%downstream_ius(0))
    end do

    do c = 1, size(cells)
        iu_idx = find_id_index(iu_ids(1:n_ius), cells(c)%iu_id)
        fill_counts(iu_idx) = fill_counts(iu_idx) + 1
        irr_units(iu_idx)%cell_ids(fill_counts(iu_idx)) = c
    end do
end subroutine build_irrigation_units

subroutine find_parallelization_order(irr_units, iu_order, level_start, level_end)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, allocatable, intent(out) :: iu_order(:)
    integer, allocatable, intent(out) :: level_start(:), level_end(:)

    logical, allocatable :: edge(:,:), processed(:)
    integer, allocatable :: indegree(:), frontier(:), start_tmp(:), end_tmp(:)
    integer :: n, i, j, k, iu_idx, frontier_n, order_n, level_n, remaining

    n = size(irr_units)
    allocate(iu_order(n))
    allocate(start_tmp(max(n, 1)), end_tmp(max(n, 1)))
    if (n == 0) then
        allocate(level_start(0), level_end(0))
        return
    end if

    allocate(edge(n, n)); edge = .false.
    do i = 1, n
        if (allocated(irr_units(i)%downstream_ius)) then
            do k = 1, size(irr_units(i)%downstream_ius)
                j = find_iu_index(irr_units, irr_units(i)%downstream_ius(k))
                if (j == 0) call stop_bad_link('downstream', irr_units(i)%id, irr_units(i)%downstream_ius(k))
                if (j /= i) edge(i, j) = .true.
            end do
        end if
        if (allocated(irr_units(i)%upstream_ius)) then
            do k = 1, size(irr_units(i)%upstream_ius)
                j = find_iu_index(irr_units, irr_units(i)%upstream_ius(k))
                if (j == 0) call stop_bad_link('upstream', irr_units(i)%id, irr_units(i)%upstream_ius(k))
                if (j /= i) edge(j, i) = .true.
            end do
        end if
    end do

    allocate(indegree(n)); indegree = 0
    do i = 1, n
        indegree(i) = count(edge(:, i))
    end do

    allocate(processed(n)); processed = .false.
    allocate(frontier(n))
    order_n = 0
    level_n = 0
    remaining = n

    do while (remaining > 0)
        frontier_n = 0
        do i = 1, n
            if (.not. processed(i) .and. indegree(i) == 0) then
                frontier_n = frontier_n + 1
                frontier(frontier_n) = i
            end if
        end do

        if (frontier_n == 0) then
            call loge('Irrigation-unit upstream/downstream links contain a cycle. '//&
                    &'Cannot build a safe water-network processing order.')
            call pause_and_stop
        end if

        level_n = level_n + 1
        start_tmp(level_n) = order_n + 1
        do k = 1, frontier_n
            iu_idx = frontier(k)
            processed(iu_idx) = .true.
            order_n = order_n + 1
            iu_order(order_n) = iu_idx
        end do
        end_tmp(level_n) = order_n

        do k = 1, frontier_n
            iu_idx = frontier(k)
            do j = 1, n
                if (edge(iu_idx, j)) indegree(j) = indegree(j) - 1
            end do
        end do
        remaining = remaining - frontier_n
    end do

    allocate(level_start(level_n), level_end(level_n))
    level_start = start_tmp(1:level_n)
    level_end = end_tmp(1:level_n)
end subroutine find_parallelization_order

! Based on measured discharge data, calculates the irrigation supply for each irrigation unit for the day.
subroutine compute_irrigation_supply(sources, links, irr_units, day, q_supply)
    type(water_source_info), allocatable, intent(in) :: sources(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: day
    real(rk), allocatable, intent(out) :: q_supply(:)

    integer :: link, source_idx, iu_idx
    real(rk) :: q_source

    allocate(q_supply(size(irr_units)))
    q_supply = 0._rk

    if (.not. allocated(sources)) return
    if (.not. allocated(links)) return

    do link = 1, size(links)
        source_idx = find_source_index(sources, links(link)%source_id)
        if (source_idx == 0) then
            call logw('Water-network link points to unknown source ID '//itoa(links(link)%source_id)//'. Ignoring link.')
            cycle
        end if

        iu_idx = find_iu_index(irr_units, links(link)%iu_id)
        if (iu_idx == 0) then
            call logw('Water-network link points to unknown irrigation-unit ID '//itoa(links(link)%iu_id)//'. Ignoring link.')
            cycle
        end if

        if (.not. allocated(sources(source_idx)%discharge)) cycle
        if (day < 1 .or. day > size(sources(source_idx)%discharge)) cycle

        q_source = sources(source_idx)%discharge(day)
        q_supply(iu_idx) = q_supply(iu_idx) + q_source * links(link)%share * links(link)%efficiency
    end do
end subroutine compute_irrigation_supply

function find_id_index(ids, id) result(idx)
    integer, intent(in) :: ids(:), id
    integer :: idx, i

    idx = 0
    do i = 1, size(ids)
        if (ids(i) == id) then
            idx = i
            return
        end if
    end do
end function find_id_index

function find_source_index(sources, source_id) result(idx)
    type(water_source_info), intent(in) :: sources(:)
    integer, intent(in) :: source_id
    integer :: idx, i

    idx = 0
    do i = 1, size(sources)
        if (sources(i)%id == source_id) then
            idx = i
            return
        end if
    end do
end function find_source_index

function find_iu_index(irr_units, iu_id) result(idx)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: iu_id
    integer :: idx, i

    idx = 0
    do i = 1, size(irr_units)
        if (irr_units(i)%id == iu_id) then
            idx = i
            return
        end if
    end do
end function find_iu_index

subroutine stop_bad_link(link_kind, iu_id, linked_id)
    character(len=*), intent(in) :: link_kind
    integer, intent(in) :: iu_id, linked_id

    call loge('Irrigation unit '//itoa(iu_id)//' references unknown '//trim(link_kind)//&
            &' irrigation unit '//itoa(linked_id)//'.')
    call pause_and_stop
end subroutine stop_bad_link

end module mod_water_network
