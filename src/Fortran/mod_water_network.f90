module mod_water_network
use mod_utility, only: rk, itoa, pause_and_stop
use mod_logger, only: loge, logw
use mod_cell, only: cell_information
implicit none
private
public :: endpoint_node, endpoint_iu, network_endpoint, node_info, link_info, irrigation_unit_info, &
        & build_irrigation_units, find_parallelization_order, compute_irrigation_supply

integer, parameter :: endpoint_node = 1
integer, parameter :: endpoint_iu = 2

type network_endpoint
    integer :: kind = 0
    integer :: id = 0
end type network_endpoint

type node_info
    integer :: id
    real(rk), allocatable :: discharge(:) ! m3/s
    logical :: is_monitored ! Monitored nodes have measured discharge data.
    logical :: is_private   ! Private nodes only supply one irrigation unit.
    integer, allocatable :: incoming_links(:)
    integer, allocatable :: outgoing_links(:)
end type node_info

type link_info
    type(network_endpoint) :: from
    type(network_endpoint) :: to
    real(rk) :: share = 1._rk ! fraction [0-1] of water that goes through this link (compared to other outgoing links from the same node).
    real(rk) :: efficiency = 1._rk
end type link_info

type irrigation_unit_info
    integer :: id
    integer, allocatable :: cell_ids(:)       ! list of the cells that belong to this irrigation unit
    integer, allocatable :: incoming_links(:) ! links pointing to this irrigation unit
    integer :: outgoing_link = 0              ! link coming out of this irrigation unit (0 if absent)
end type irrigation_unit_info

contains

subroutine build_irrigation_units(cells, links, irr_units)
    type(cell_information), intent(in) :: cells(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), allocatable, intent(out) :: irr_units(:)

    integer, allocatable :: iu_ids(:), cell_counts(:), fill_counts(:), incoming_counts(:), outgoing_counts(:)
    integer :: c, iu_idx, n_ius, link_idx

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
    allocate(incoming_counts(n_ius)); incoming_counts = 0
    allocate(outgoing_counts(n_ius)); outgoing_counts = 0

    do c = 1, size(cells)
        iu_idx = find_id_index(iu_ids(1:n_ius), cells(c)%iu_id)
        cell_counts(iu_idx) = cell_counts(iu_idx) + 1
    end do

    if (allocated(links)) then
        do link_idx = 1, size(links)
            if (links(link_idx)%to%kind == endpoint_iu) then
                iu_idx = find_id_index(iu_ids(1:n_ius), links(link_idx)%to%id)
                if (iu_idx > 0) incoming_counts(iu_idx) = incoming_counts(iu_idx) + 1
            end if
            if (links(link_idx)%from%kind == endpoint_iu) then
                iu_idx = find_id_index(iu_ids(1:n_ius), links(link_idx)%from%id)
                if (iu_idx > 0) outgoing_counts(iu_idx) = outgoing_counts(iu_idx) + 1
            end if
        end do
    end if

    do iu_idx = 1, n_ius
        irr_units(iu_idx)%id = iu_ids(iu_idx)
        allocate(irr_units(iu_idx)%cell_ids(cell_counts(iu_idx)))
        allocate(irr_units(iu_idx)%incoming_links(incoming_counts(iu_idx)))
        if (outgoing_counts(iu_idx) > 1) then
            call loge('Irrigation unit '//itoa(iu_ids(iu_idx))//' has more than one outgoing water-network link. '//&
                    &'Only one outgoing link per irrigation unit is currently supported.')
            call pause_and_stop
        end if
    end do

    fill_counts = 0
    do c = 1, size(cells)
        iu_idx = find_id_index(iu_ids(1:n_ius), cells(c)%iu_id)
        fill_counts(iu_idx) = fill_counts(iu_idx) + 1
        irr_units(iu_idx)%cell_ids(fill_counts(iu_idx)) = c
    end do

    incoming_counts = 0
    outgoing_counts = 0
    if (allocated(links)) then
        do link_idx = 1, size(links)
            if (links(link_idx)%to%kind == endpoint_iu) then
                iu_idx = find_id_index(iu_ids(1:n_ius), links(link_idx)%to%id)
                if (iu_idx > 0) then
                    incoming_counts(iu_idx) = incoming_counts(iu_idx) + 1
                    irr_units(iu_idx)%incoming_links(incoming_counts(iu_idx)) = link_idx
                end if
            end if
            if (links(link_idx)%from%kind == endpoint_iu) then
                iu_idx = find_id_index(iu_ids(1:n_ius), links(link_idx)%from%id)
                if (iu_idx > 0) then
                    irr_units(iu_idx)%outgoing_link = link_idx
                end if
            end if
        end do
    end if
end subroutine build_irrigation_units

subroutine find_parallelization_order(nodes, links, irr_units, iu_order, level_start, level_end)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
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

    call validate_links(nodes, links, irr_units)
    call build_iu_dependency_edges(nodes, links, irr_units, edge)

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
            call loge('Water-network links contain a cycle involving irrigation units. Cannot build a safe processing order.')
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

! Based on measured node discharge data, calculates direct irrigation supply for each IU for the day.
subroutine compute_irrigation_supply(nodes, links, irr_units, day, q_supply)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: day
    real(rk), allocatable, intent(out) :: q_supply(:)

    integer :: link_idx, node_idx, iu_idx
    real(rk) :: q_node

    allocate(q_supply(size(irr_units)))
    q_supply = 0._rk

    if (.not. allocated(nodes)) return
    if (.not. allocated(links)) return

    do link_idx = 1, size(links)
        if (links(link_idx)%from%kind /= endpoint_node) cycle
        if (links(link_idx)%to%kind /= endpoint_iu) cycle

        node_idx = find_node_index(nodes, links(link_idx)%from%id)
        if (node_idx == 0) then
            call logw('Water-network link points from unknown node with ID '//itoa(links(link_idx)%from%id)// '. Ignoring link.')
            cycle
        end if

        iu_idx = find_iu_index(irr_units, links(link_idx)%to%id)
        if (iu_idx == 0) then
            call logw('Water-network link points to unknown IU with ID '//itoa(links(link_idx)%to%id)//'. Ignoring link.')
            cycle
        end if

        if (.not. allocated(nodes(node_idx)%discharge)) cycle
        if (day < 1 .or. day > size(nodes(node_idx)%discharge)) cycle

        q_node = nodes(node_idx)%discharge(day)
        q_supply(iu_idx) = q_supply(iu_idx) + q_node * links(link_idx)%share * links(link_idx)%efficiency
    end do
end subroutine compute_irrigation_supply

subroutine build_iu_dependency_edges(nodes, links, irr_units, edge)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    logical, allocatable, intent(out) :: edge(:,:)

    logical, allocatable :: visited_nodes(:)
    integer :: i, link_idx, next_iu

    allocate(edge(size(irr_units), size(irr_units)))
    edge = .false.

    do i = 1, size(irr_units)
        link_idx = irr_units(i)%outgoing_link
        if (link_idx == 0) cycle

            if (links(link_idx)%to%kind == endpoint_iu) then
                next_iu = find_iu_index(irr_units, links(link_idx)%to%id)
                if (next_iu /= 0 .and. next_iu /= i) edge(i, next_iu) = .true.
            else if (links(link_idx)%to%kind == endpoint_node) then
                if (allocated(nodes)) then
                    allocate(visited_nodes(size(nodes))); visited_nodes = .false.
                else
                    allocate(visited_nodes(0))
                end if
                call add_reachable_iu_edges_from_node(i, links(link_idx)%to%id, nodes, links, irr_units, visited_nodes, edge)
                deallocate(visited_nodes)
            end if
    end do
end subroutine build_iu_dependency_edges

recursive subroutine add_reachable_iu_edges_from_node(origin_iu, node_id, nodes, links, irr_units, visited_nodes, edge)
    integer, intent(in) :: origin_iu, node_id
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    logical, intent(inout) :: visited_nodes(:), edge(:,:)

    integer :: node_idx, link_idx, k, next_iu

    if (.not. allocated(nodes)) return
    if (.not. allocated(links)) return

    node_idx = find_node_index(nodes, node_id)
    if (node_idx == 0) return
    if (visited_nodes(node_idx)) return
    visited_nodes(node_idx) = .true.

    do k = 1, size(links)
        if (links(k)%from%kind /= endpoint_node) cycle
        if (links(k)%from%id /= node_id) cycle
        link_idx = k

        if (links(link_idx)%to%kind == endpoint_iu) then
            next_iu = find_iu_index(irr_units, links(link_idx)%to%id)
            if (next_iu /= 0 .and. next_iu /= origin_iu) edge(origin_iu, next_iu) = .true.
        else if (links(link_idx)%to%kind == endpoint_node) then
            call add_reachable_iu_edges_from_node(origin_iu, links(link_idx)%to%id, nodes, links, irr_units, visited_nodes, edge)
        end if
    end do
end subroutine add_reachable_iu_edges_from_node

subroutine validate_links(nodes, links, irr_units)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)

    integer :: link_idx

    if (.not. allocated(links)) return

    do link_idx = 1, size(links)
        call validate_endpoint(nodes, irr_units, links(link_idx)%from, 'start', link_idx)
        call validate_endpoint(nodes, irr_units, links(link_idx)%to, 'end', link_idx)
    end do
end subroutine validate_links

subroutine validate_endpoint(nodes, irr_units, endpoint, role, link_idx)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    type(network_endpoint), intent(in) :: endpoint
    character(len=*), intent(in) :: role
    integer, intent(in) :: link_idx

    select case(endpoint%kind)
        case(endpoint_node)
            if (.not. allocated(nodes) .or. find_node_index(nodes, endpoint%id) == 0) then
                call stop_bad_endpoint(role, link_idx, 'node', endpoint%id)
            end if
        case(endpoint_iu)
            if (find_iu_index(irr_units, endpoint%id) == 0) then
                call stop_bad_endpoint(role, link_idx, 'irrigation unit', endpoint%id)
            end if
        case default
            call loge('Water-network link '//itoa(link_idx)//' has an unknown endpoint kind at its '//trim(role)//'.')
            call pause_and_stop
    end select
end subroutine validate_endpoint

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

function find_node_index(nodes, node_id) result(idx)
    type(node_info), intent(in) :: nodes(:)
    integer, intent(in) :: node_id
    integer :: idx, i

    idx = 0
    do i = 1, size(nodes)
        if (nodes(i)%id == node_id) then
            idx = i
            return
        end if
    end do
end function find_node_index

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

subroutine stop_bad_endpoint(role, link_idx, endpoint_label, endpoint_id)
    character(len=*), intent(in) :: role, endpoint_label
    integer, intent(in) :: link_idx, endpoint_id

    call loge('Water-network link '//itoa(link_idx)//' references unknown '//trim(endpoint_label)//&
            &' ID '//itoa(endpoint_id)//' at its '//trim(role)//' endpoint.')
    call pause_and_stop
end subroutine stop_bad_endpoint

end module mod_water_network
