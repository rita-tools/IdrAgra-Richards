module mod_water_network
use mod_utility, only: rk, itoa, pause_and_stop, split_into_tokens, lower_case, assign_value, import_time_series
use mod_logger, only: loge, logw, logi
use mod_cell, only: cell_information
use mod_settings, only: opts, paths
use mod_spacetime, only: date_type, build_date_strings, add_days, same_month_day_in_year, date_to_ordinal
use mod_technical, only: delimiter
implicit none
private
public :: node_info, link_info, irrigation_unit_info, parallelization_rules, import_water_network, import_iu_turns, &
        & build_network_adjacency, build_irrigation_units, find_parallelization_order, get_iu_supply,              &
        & compute_network_flows, get_turn_status

integer, parameter :: measured_source = 1
integer, parameter :: private_well    = 2
integer, parameter :: collective_well = 3
integer, parameter :: junction        = 4
integer, parameter :: irrigation_unit = 5
real(rk), parameter :: seconds_per_day = 86400._rk

type node_info
    integer :: id = 0
    integer :: kind = junction
    real(rk), allocatable :: discharge(:)     ! m3/s, for measured source nodes.
    integer, allocatable :: incoming_links(:) ! derived from the canonical link list.
    integer, allocatable :: outgoing_links(:) ! derived from the canonical link list.
end type node_info

type link_info
    integer :: id = 0
    integer :: from_node = 0
    integer :: to_node = 0
    real(rk) :: share = 1._rk      ! fraction [0-1] of water conveyed from from_node into this link (out of all other links coming out of from_node).
    real(rk) :: efficiency = 1._rk ! fraction [0-1] of water retained along the link.
end type link_info

type irrigation_unit_info
    integer :: id = 0                         ! IU id; for networked IUs, equal to the node id.
    integer :: node_index = 0                 ! index in the node array, or 0 if this IU is not represented as a node.
    integer :: turn_period_days = 0
    logical, allocatable :: turn_active(:)
    integer, allocatable :: cell_ids(:)       ! cells belonging to this irrigation unit.
    integer, allocatable :: incoming_links(:) ! links pointing to the IU node.
    integer :: outgoing_link = 0              ! link coming out of the IU node (0 if absent).
end type irrigation_unit_info

type parallelization_rules
    integer, allocatable :: iu_ordered_list(:) ! IU indices ordered by dependency, e.g. = [3, 7, 1, 5, 2, 4]
    integer, allocatable :: iu_level_start(:)  ! First ordered-list position of each independent IU level.
    integer, allocatable :: iu_level_end(:)    ! Last ordered-list position of each independent IU level.
end type parallelization_rules

contains

subroutine import_water_network(nodes, links)
    type(node_info), allocatable, intent(out) :: nodes(:)
    type(link_info), allocatable, intent(out) :: links(:)

    character(len=1024) :: nodes_file, links_file, flow_folder

    if (.not. opts%use_water_availability) return

    nodes_file = append_path(paths%irr_network_fold, 'Nodes.txt')
    links_file = append_path(paths%irr_network_fold, 'Links.txt')
    flow_folder = append_path(paths%irr_network_fold, 'Measured flow')

    call logi('Importing irrigation distribution network...')
    call read_network_nodes(nodes_file, nodes)
    call read_network_links(links_file, links)
    call build_network_adjacency(nodes, links)
    call read_measured_source_flows(flow_folder, nodes)
    call logi('Irrigation distribution network successfully imported.')
end subroutine import_water_network

subroutine import_iu_turns(irr_units)
    type(irrigation_unit_info), intent(inout) :: irr_units(:)

    character(len=1024) :: turns_file
    character(len=512) :: line
    character(len=64) :: tokens(16)
    logical, allocatable :: found_turn(:)
    integer :: unit, ios, n_tokens, iu_id, period_days, iu_idx

    if (.not. opts%use_irrigation_turns) return

    turns_file = append_path(paths%irr_turns_fold, 'turns.txt')

    call logi('Importing irrigation-unit turns...')
    call open_existing_file(turns_file, unit)

    allocate(found_turn(size(irr_units)))
    found_turn = .false.

    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens < 2) cycle
        if (.not. is_integer_token(tokens(1))) cycle

        read(tokens(1), *) iu_id
        read(tokens(2), *, iostat=ios) period_days
        if (ios /= 0) then
            call loge('Could not read turn return period for irrigation unit '//trim(tokens(1))//' in '//trim(turns_file)//'.')
            call pause_and_stop
        end if

        iu_idx = find_iu_index(irr_units, iu_id)
        if (iu_idx == 0) then
            call logw('Turns file references irrigation unit '//itoa(iu_id)//', but no matching simulation IU was found.')
            cycle
        end if

        if (period_days < 1) then
            call loge('Turn return period for irrigation unit '//itoa(iu_id)//' must be >= 1 day.')
            call pause_and_stop
        end if

        irr_units(iu_idx)%turn_period_days = period_days
        call fill_turn_calendar(irr_units(iu_idx))
        found_turn(iu_idx) = .true.
    end do
    close(unit)

    do iu_idx = 1, size(irr_units)
        if (.not. found_turn(iu_idx)) then
            call loge('Irrigation turns are enabled, but turns.txt does not define a return period for IU '//&
                    & itoa(irr_units(iu_idx)%id)//'.')
            call pause_and_stop
        end if
    end do

    call logi('Irrigation-unit turns successfully imported.')
end subroutine import_iu_turns

logical function get_turn_status(irr_unit, day) result(turn_allowed)
    type(irrigation_unit_info), intent(in) :: irr_unit
    integer, intent(in) :: day

    turn_allowed = .true.

    if (.not. opts%use_irrigation_turns) return

    if (.not. allocated(irr_unit%turn_active)) then
        turn_allowed = .false.
    else if (day < 1 .or. day > size(irr_unit%turn_active)) then
        turn_allowed = .false.
    else
        turn_allowed = irr_unit%turn_active(day)
    end if
end function get_turn_status

subroutine build_network_adjacency(nodes, links)
    type(node_info), allocatable, intent(inout) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)

    integer, allocatable :: incoming_counts(:), outgoing_counts(:)
    integer :: link_idx, from_idx, to_idx

    if (.not. allocated(nodes)) return

    do from_idx = 1, size(nodes)
        if (allocated(nodes(from_idx)%incoming_links)) deallocate(nodes(from_idx)%incoming_links)
        if (allocated(nodes(from_idx)%outgoing_links)) deallocate(nodes(from_idx)%outgoing_links)
    end do

    if (.not. allocated(links)) then
        do from_idx = 1, size(nodes)
            allocate(nodes(from_idx)%incoming_links(0), nodes(from_idx)%outgoing_links(0))
        end do
        return
    end if

    call validate_links(nodes, links)

    allocate(incoming_counts(size(nodes))); incoming_counts = 0
    allocate(outgoing_counts(size(nodes))); outgoing_counts = 0

    do link_idx = 1, size(links)
        from_idx = find_node_index(nodes, links(link_idx)%from_node)
        to_idx = find_node_index(nodes, links(link_idx)%to_node)
        outgoing_counts(from_idx) = outgoing_counts(from_idx) + 1
        incoming_counts(to_idx) = incoming_counts(to_idx) + 1
    end do

    do from_idx = 1, size(nodes)
        allocate(nodes(from_idx)%incoming_links(incoming_counts(from_idx)))
        allocate(nodes(from_idx)%outgoing_links(outgoing_counts(from_idx)))
    end do

    incoming_counts = 0
    outgoing_counts = 0
    do link_idx = 1, size(links)
        from_idx = find_node_index(nodes, links(link_idx)%from_node)
        to_idx = find_node_index(nodes, links(link_idx)%to_node)
        outgoing_counts(from_idx) = outgoing_counts(from_idx) + 1
        incoming_counts(to_idx) = incoming_counts(to_idx) + 1
        nodes(from_idx)%outgoing_links(outgoing_counts(from_idx)) = link_idx
        nodes(to_idx)%incoming_links(incoming_counts(to_idx)) = link_idx
    end do
end subroutine build_network_adjacency

subroutine build_irrigation_units(cells, nodes, links, irr_units)
    type(cell_information), intent(in) :: cells(:)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), allocatable, intent(out) :: irr_units(:)

    integer, allocatable :: iu_ids(:), cell_counts(:), fill_counts(:), incoming_counts(:), outgoing_counts(:)
    integer :: c, iu_idx, n_ius, link_idx, from_idx, to_idx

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

    if (allocated(nodes) .and. allocated(links)) then
        call validate_links(nodes, links)
        do link_idx = 1, size(links)
            from_idx = find_node_index(nodes, links(link_idx)%from_node)
            to_idx = find_node_index(nodes, links(link_idx)%to_node)

            if (nodes(to_idx)%kind == irrigation_unit) then
                iu_idx = find_id_index(iu_ids(1:n_ius), nodes(to_idx)%id)
                if (iu_idx > 0) incoming_counts(iu_idx) = incoming_counts(iu_idx) + 1
            end if

            if (nodes(from_idx)%kind == irrigation_unit) then
                iu_idx = find_id_index(iu_ids(1:n_ius), nodes(from_idx)%id)
                if (iu_idx > 0) outgoing_counts(iu_idx) = outgoing_counts(iu_idx) + 1
            end if
        end do
    end if

    do iu_idx = 1, n_ius
        irr_units(iu_idx)%id = iu_ids(iu_idx)
        if (allocated(nodes)) then
            irr_units(iu_idx)%node_index = find_node_index(nodes, iu_ids(iu_idx))
            if (irr_units(iu_idx)%node_index > 0 .and. nodes(irr_units(iu_idx)%node_index)%kind /= irrigation_unit) then
                call loge('Irrigation unit '//itoa(iu_ids(iu_idx))//' is represented by a water-network node, '//&
                        &'but that node is not marked as an irrigation-unit node.')
                call pause_and_stop
            end if
        end if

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
    if (allocated(nodes) .and. allocated(links)) then
        do link_idx = 1, size(links)
            from_idx = find_node_index(nodes, links(link_idx)%from_node)
            to_idx = find_node_index(nodes, links(link_idx)%to_node)

            if (nodes(to_idx)%kind == irrigation_unit) then
                iu_idx = find_id_index(iu_ids(1:n_ius), nodes(to_idx)%id)
                if (iu_idx > 0) then
                    incoming_counts(iu_idx) = incoming_counts(iu_idx) + 1
                    irr_units(iu_idx)%incoming_links(incoming_counts(iu_idx)) = link_idx
                end if
            end if

            if (nodes(from_idx)%kind == irrigation_unit) then
                iu_idx = find_id_index(iu_ids(1:n_ius), nodes(from_idx)%id)
                if (iu_idx > 0) then
                    outgoing_counts(iu_idx) = outgoing_counts(iu_idx) + 1
                    irr_units(iu_idx)%outgoing_link = link_idx
                end if
            end if
        end do
    end if
end subroutine build_irrigation_units

subroutine find_parallelization_order(nodes, links, irr_units, parallelization)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    type(parallelization_rules), intent(out) :: parallelization

    logical, allocatable :: edge(:,:), processed(:)
    integer, allocatable :: indegree(:), frontier(:), start_tmp(:), end_tmp(:)
    integer :: n, i, j, k, iu_idx, frontier_n, order_n, level_n, remaining

    n = size(irr_units)
    allocate(parallelization%iu_ordered_list(n))
    allocate(start_tmp(max(n, 1)), end_tmp(max(n, 1)))
    if (n == 0) then
        allocate(parallelization%iu_level_start(0), parallelization%iu_level_end(0))
        return
    end if

    call validate_links(nodes, links)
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
            parallelization%iu_ordered_list(order_n) = iu_idx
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

    allocate(parallelization%iu_level_start(level_n), parallelization%iu_level_end(level_n))
    parallelization%iu_level_start = start_tmp(1:level_n)
    parallelization%iu_level_end = end_tmp(1:level_n)
end subroutine find_parallelization_order

! Computes the water available to one IU by walking upstream through the network.
function get_iu_supply(nodes, links, irr_units, iu_idx, day, iu_supply_m3) result(supply_m3)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: iu_idx
    integer, intent(in) :: day
    real(rk), intent(in) :: iu_supply_m3(:)
    real(rk) :: supply_m3

    logical, allocatable :: visited_nodes(:)
    integer :: link_idx, from_idx

    supply_m3 = 0._rk
    if (.not. allocated(nodes)) return
    if (.not. allocated(links)) return
    if (iu_idx < 1 .or. iu_idx > size(irr_units)) return
    if (.not. allocated(irr_units(iu_idx)%incoming_links)) return

    call validate_links(nodes, links)

    allocate(visited_nodes(size(nodes)))
    do link_idx = 1, size(irr_units(iu_idx)%incoming_links) ! Loops over all links pointing to this IU node
        visited_nodes = .false.
        from_idx = find_node_index(nodes, links(irr_units(iu_idx)%incoming_links(link_idx))%from_node)
        supply_m3 = supply_m3 + node_available_m3(nodes, links, irr_units, from_idx, day, iu_supply_m3, visited_nodes) * &
                              & links(irr_units(iu_idx)%incoming_links(link_idx))%share                                * &
                              & links(irr_units(iu_idx)%incoming_links(link_idx))%efficiency
    end do
end function get_iu_supply

! Reconstructs daily link flows for output from source flows and final IU leftovers.
subroutine compute_network_flows(nodes, links, irr_units, day, iu_supply_m3, q_link_flow)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: day
    real(rk), intent(in) :: iu_supply_m3(:)
    real(rk), allocatable, intent(out) :: q_link_flow(:)

    logical, allocatable :: visited_nodes(:)
    integer :: link_idx, from_idx

    if (allocated(links)) then
        allocate(q_link_flow(size(links)))
    else
        allocate(q_link_flow(0))
    end if
    q_link_flow = 0._rk

    if (.not. allocated(nodes)) return
    if (.not. allocated(links)) return

    call validate_links(nodes, links)

    allocate(visited_nodes(size(nodes)))
    do link_idx = 1, size(links)
        visited_nodes = .false.
        from_idx = find_node_index(nodes, links(link_idx)%from_node)
        q_link_flow(link_idx) = node_available_m3(nodes, links, irr_units, from_idx, day, iu_supply_m3, visited_nodes) * &
                              & links(link_idx)%share * links(link_idx)%efficiency / seconds_per_day
    end do
end subroutine compute_network_flows

recursive function node_available_m3(nodes, links, irr_units, node_idx, day, iu_supply_m3, visited_nodes) result(available_m3)
    type(node_info), intent(in) :: nodes(:)
    type(link_info), intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    integer, intent(in) :: node_idx, day
    real(rk), intent(in) :: iu_supply_m3(:)
    logical, intent(inout) :: visited_nodes(:)
    real(rk) :: available_m3

    integer :: link_idx, from_idx, iu_idx

    available_m3 = 0._rk
    if (node_idx < 1 .or. node_idx > size(nodes)) return

    if (visited_nodes(node_idx)) then
        call loge('Water-network links contain a cycle. Cannot route source discharge safely.')
        call pause_and_stop
    end if
    visited_nodes(node_idx) = .true.

    if (nodes(node_idx)%kind == irrigation_unit) then
        iu_idx = find_iu_index(irr_units, nodes(node_idx)%id)
        if (iu_idx > 0 .and. iu_idx <= size(iu_supply_m3)) available_m3 = iu_supply_m3(iu_idx)
        visited_nodes(node_idx) = .false.
        return
    end if

    if (allocated(nodes(node_idx)%discharge)) then
        if (day >= 1 .and. day <= size(nodes(node_idx)%discharge)) then
            available_m3 = available_m3 + nodes(node_idx)%discharge(day) * seconds_per_day
        end if
    end if

    if (allocated(nodes(node_idx)%incoming_links)) then
        do link_idx = 1, size(nodes(node_idx)%incoming_links)
            from_idx = find_node_index(nodes, links(nodes(node_idx)%incoming_links(link_idx))%from_node)
            available_m3 = available_m3 + node_available_m3(nodes, links, irr_units, from_idx, day, iu_supply_m3, &
                                                         & visited_nodes) *                                      &
                                      & links(nodes(node_idx)%incoming_links(link_idx))%share *                   &
                                      & links(nodes(node_idx)%incoming_links(link_idx))%efficiency
        end do
    end if

    visited_nodes(node_idx) = .false.
end function node_available_m3

subroutine build_iu_dependency_edges(nodes, links, irr_units, edge)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    logical, allocatable, intent(out) :: edge(:,:)

    logical, allocatable :: visited_nodes(:)
    integer :: i, link_idx, to_idx, next_iu

    allocate(edge(size(irr_units), size(irr_units)))
    edge = .false.

    if (.not. allocated(nodes)) return
    if (.not. allocated(links)) return

    do i = 1, size(irr_units)
        link_idx = irr_units(i)%outgoing_link
        if (link_idx == 0) cycle

        to_idx = find_node_index(nodes, links(link_idx)%to_node)
        if (nodes(to_idx)%kind == irrigation_unit) then
            next_iu = find_iu_index(irr_units, nodes(to_idx)%id)
            if (next_iu /= 0 .and. next_iu /= i) edge(i, next_iu) = .true.
        else
            allocate(visited_nodes(size(nodes))); visited_nodes = .false.
            call add_reachable_iu_edges_from_node(i, links(link_idx)%to_node, nodes, links, irr_units, visited_nodes, edge)
            deallocate(visited_nodes)
        end if
    end do
end subroutine build_iu_dependency_edges

recursive subroutine add_reachable_iu_edges_from_node(origin_iu, node_id, nodes, links, irr_units, visited_nodes, edge)
    integer, intent(in) :: origin_iu, node_id
    type(node_info), intent(in) :: nodes(:)
    type(link_info), intent(in) :: links(:)
    type(irrigation_unit_info), intent(in) :: irr_units(:)
    logical, intent(inout) :: visited_nodes(:), edge(:,:)

    integer :: node_idx, link_idx, to_idx, next_iu

    node_idx = find_node_index(nodes, node_id)
    if (node_idx == 0) return
    if (visited_nodes(node_idx)) return
    visited_nodes(node_idx) = .true.

    do link_idx = 1, size(links)
        if (links(link_idx)%from_node /= node_id) cycle

        to_idx = find_node_index(nodes, links(link_idx)%to_node)
        if (nodes(to_idx)%kind == irrigation_unit) then
            next_iu = find_iu_index(irr_units, nodes(to_idx)%id)
            if (next_iu /= 0 .and. next_iu /= origin_iu) edge(origin_iu, next_iu) = .true.
        else
            call add_reachable_iu_edges_from_node(origin_iu, links(link_idx)%to_node, nodes, links, irr_units, &
                    & visited_nodes, edge)
        end if
    end do
end subroutine add_reachable_iu_edges_from_node

subroutine validate_links(nodes, links)
    type(node_info), allocatable, intent(in) :: nodes(:)
    type(link_info), allocatable, intent(in) :: links(:)

    integer :: link_idx

    if (.not. allocated(links)) return
    if (.not. allocated(nodes)) then
        call loge('Water-network links were provided, but no water-network nodes are allocated.')
        call pause_and_stop
    end if

    do link_idx = 1, size(links)
        if (find_node_index(nodes, links(link_idx)%from_node) == 0) then
            call stop_bad_endpoint('start', link_idx, links(link_idx)%from_node)
        end if
        if (find_node_index(nodes, links(link_idx)%to_node) == 0) then
            call stop_bad_endpoint('end', link_idx, links(link_idx)%to_node)
        end if
    end do
end subroutine validate_links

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

subroutine stop_bad_endpoint(role, link_idx, node_id)
    character(len=*), intent(in) :: role
    integer, intent(in) :: link_idx, node_id

    call loge('Water-network link '//itoa(link_idx)//' references unknown node ID '//itoa(node_id)//&
            &' at its '//trim(role)//' endpoint.')
    call pause_and_stop
end subroutine stop_bad_endpoint

subroutine read_network_nodes(file_path, nodes)
    character(len=*), intent(in) :: file_path
    type(node_info), allocatable, intent(out) :: nodes(:)

    character(len=512) :: line
    character(len=64) :: tokens(16)
    integer :: unit, ios, n_tokens, n_records, row

    n_records = count_numeric_records(file_path, 2)
    allocate(nodes(n_records))

    call open_existing_file(file_path, unit)
    row = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens < 2) cycle
        if (.not. is_integer_token(tokens(1))) cycle

        row = row + 1
        read(tokens(1), *) nodes(row)%id
        nodes(row)%kind = parse_node_kind(tokens(2))
    end do
    close(unit)
end subroutine read_network_nodes

subroutine read_network_links(file_path, links)
    character(len=*), intent(in) :: file_path
    type(link_info), allocatable, intent(out) :: links(:)

    character(len=512) :: line
    character(len=64) :: tokens(16)
    integer :: unit, ios, n_tokens, n_records, row

    n_records = count_numeric_records(file_path, 3)
    allocate(links(n_records))

    call open_existing_file(file_path, unit)
    row = 0
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens < 3) cycle
        if (.not. is_integer_token(tokens(1))) cycle

        row = row + 1
        if (n_tokens >= 5) then
            read(tokens(1), *) links(row)%id
            read(tokens(2), *) links(row)%from_node
            read(tokens(3), *) links(row)%to_node
            call assign_value(tokens(4), links(row)%share)
            call assign_value(tokens(5), links(row)%efficiency)
        else if (n_tokens == 4 .and. is_integer_token(tokens(3))) then
            read(tokens(1), *) links(row)%id
            read(tokens(2), *) links(row)%from_node
            read(tokens(3), *) links(row)%to_node
            call assign_value(tokens(4), links(row)%share)
        else
            links(row)%id = row
            read(tokens(1), *) links(row)%from_node
            read(tokens(2), *) links(row)%to_node
            call assign_value(tokens(3), links(row)%share)
            if (n_tokens >= 4) call assign_value(tokens(4), links(row)%efficiency)
        end if
    end do
    close(unit)
end subroutine read_network_links

subroutine read_measured_source_flows(flow_folder, nodes)
    character(len=*), intent(in) :: flow_folder
    type(node_info), intent(inout) :: nodes(:)

    integer :: node_idx
    character(len=10), allocatable :: expected_dates(:)
    character(len=1024) :: flow_path
    character(len=64) :: file_name
    real(rk), allocatable :: flow_ts(:,:)

    expected_dates = build_date_strings(opts%start_date, opts%sim_length)
    flow_path = append_path(flow_folder, '')

    do node_idx = 1, size(nodes)
        if (nodes(node_idx)%kind /= measured_source) cycle
        file_name = trim("Node " // itoa(nodes(node_idx)%id)) // '.txt'
        flow_ts = import_time_series(opts%sim_length, 1, flow_path, file_name, .true., expected_dates)
        nodes(node_idx)%discharge = flow_ts(1, :)
    end do
end subroutine read_measured_source_flows

subroutine fill_turn_calendar(irr_unit)
    type(irrigation_unit_info), intent(inout) :: irr_unit

    integer :: d, current_ordinal, season_start_ordinal, irr_start_ordinal, irr_end_ordinal
    type(date_type) :: current_date, season_start_date

    if (allocated(irr_unit%turn_active)) deallocate(irr_unit%turn_active)
    allocate(irr_unit%turn_active(opts%sim_length))
    irr_unit%turn_active = .false.

    if (.not. opts%irr_season_is_recurring) then
        current_date = opts%start_date
        irr_start_ordinal = date_to_ordinal(opts%irr_s_start)
        irr_end_ordinal = date_to_ordinal(opts%irr_s_end)

        do d = 1, opts%sim_length
            current_ordinal = date_to_ordinal(current_date)
            if (current_ordinal >= irr_start_ordinal .and. current_ordinal <= irr_end_ordinal) then
                irr_unit%turn_active(d) = mod(current_ordinal - irr_start_ordinal, irr_unit%turn_period_days) == 0
            end if
            current_date = add_days(current_date, 1)
        end do
        return
    end if

    current_date = opts%start_date
    do d = 1, opts%sim_length
        if (is_in_irrigation_season(current_date)) then
            season_start_date = season_start_for_date(current_date)
            current_ordinal = date_to_ordinal(current_date)
            season_start_ordinal = date_to_ordinal(season_start_date)
            irr_unit%turn_active(d) = mod(current_ordinal - season_start_ordinal, irr_unit%turn_period_days) == 0
        end if
        current_date = add_days(current_date, 1)
    end do
end subroutine fill_turn_calendar

function is_in_irrigation_season(dt) result(is_in_season)
    type(date_type), intent(in) :: dt
    logical :: is_in_season
    integer :: current_key, start_key, end_key

    current_key = month_day_key(dt)
    start_key = month_day_key(opts%irr_s_start)
    end_key = month_day_key(opts%irr_s_end)

    if (start_key <= end_key) then
        is_in_season = current_key >= start_key .and. current_key <= end_key
    else
        is_in_season = current_key >= start_key .or. current_key <= end_key
    end if
end function is_in_irrigation_season

function season_start_for_date(dt) result(season_start)
    type(date_type), intent(in) :: dt
    type(date_type) :: season_start
    integer :: current_key, start_key, end_key

    current_key = month_day_key(dt)
    start_key = month_day_key(opts%irr_s_start)
    end_key = month_day_key(opts%irr_s_end)

    season_start = same_month_day_in_year(opts%irr_s_start, dt%year)
    if (start_key > end_key .and. current_key <= end_key) then
        season_start = same_month_day_in_year(opts%irr_s_start, dt%year - 1)
    end if
end function season_start_for_date

pure function month_day_key(dt) result(key)
    type(date_type), intent(in) :: dt
    integer :: key

    key = dt%month * 100 + dt%day
end function month_day_key

function count_numeric_records(file_path, min_tokens) result(n_records)
    character(len=*), intent(in) :: file_path
    integer, intent(in) :: min_tokens
    integer :: n_records

    character(len=512) :: line
    character(len=64) :: tokens(16)
    integer :: unit, ios, n_tokens

    n_records = 0
    call open_existing_file(file_path, unit)
    do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
        call split_into_tokens(line, tokens, n_tokens)
        if (n_tokens < min_tokens) cycle
        if (.not. is_integer_token(tokens(1))) cycle
        n_records = n_records + 1
    end do
    close(unit)
end function count_numeric_records

function parse_node_kind(token) result(kind)
    character(len=*), intent(in) :: token
    integer :: kind, ios
    character(len=64) :: key

    read(token, *, iostat=ios) kind
    if (ios == 0) then
        call validate_node_kind(kind, token)
        return
    end if

    key = lower_case(trim(token))
    select case(key)
        case('source', 'measured_source', 'measuredsource', 'monitored_source', 'monitoredsource', &
           & 'public_measured_source', 'publicmeasuredsource')
            kind = measured_source
        case('junction', 'node')
            kind = junction
        case('iu', 'irrigation_unit', 'irrigationunit')
            kind = irrigation_unit
        case('private_source', 'privatesource', 'unmeasured_private_source', 'unmeasuredprivatesource', &
           & 'private_unmeasured_source', 'privateunmeasuredsource')
            kind = private_well
        case('collective_source', 'collectivesource', 'public_source', 'publicsource', &
           & 'unmeasured_collective_source', 'unmeasuredcollectivesource', &
           & 'collective_unmeasured_source', 'collectiveunmeasuredsource')
            kind = collective_well
        case default
            call loge('Unknown water-network node kind "'//trim(token)//'".')
            call pause_and_stop
    end select
end function parse_node_kind

subroutine validate_node_kind(kind, token)
    integer, intent(in) :: kind
    character(len=*), intent(in) :: token

    select case(kind)
        case(measured_source, junction, irrigation_unit, private_well, collective_well)
            return
        case default
            call loge('Unknown water-network node kind "'//trim(token)//'".')
            call pause_and_stop
    end select
end subroutine validate_node_kind

function is_integer_token(token) result(is_integer)
    character(len=*), intent(in) :: token
    logical :: is_integer
    integer :: ios, value

    read(token, *, iostat=ios) value
    is_integer = ios == 0
end function is_integer_token

subroutine open_existing_file(file_path, unit)
    character(len=*), intent(in) :: file_path
    integer, intent(out) :: unit

    integer :: ios
    logical :: exists

    inquire(file=trim(file_path), exist=exists)
    if (.not. exists) then
        call loge('Input file not found at '//trim(file_path)//'.')
        call pause_and_stop
    end if

    open(newunit=unit, file=trim(file_path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        call loge('Input file exists but cannot be opened: '//trim(file_path)//'.')
        call pause_and_stop
    end if
end subroutine open_existing_file

function append_path(base, child) result(full_path)
    character(len=*), intent(in) :: base, child
    character(len=1024) :: full_path
    character(len=1024) :: clean_base
    integer :: n, sep_len

    clean_base = trim(base)
    n = len_trim(clean_base)
    sep_len = len_trim(delimiter)
    if (n == 0) then
        full_path = trim(child)
    else if (n >= sep_len .and. clean_base(n-sep_len+1:n) == delimiter(:sep_len)) then
        full_path = trim(clean_base)//trim(child)
    else
        full_path = trim(clean_base)//trim(delimiter)//trim(child)
    end if
end function append_path

end module mod_water_network
