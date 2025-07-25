module mod_cn_table
implicit none
private
public :: import_cn_table, cn_table

integer :: cn_table(4, 9, 3)

contains

subroutine import_cn_table()

  !         (soil group, crop class, hydrologic condition)
    cn_table(:         , :         , :                   ) = 0

    ! todo: add bare soil and rice. Consider adding operations (e.g. residue management...)
    ! todo: some value differ from idragraV2

    ! ==== BARE SOIL (1) ====
!                     [A , B , C , D ]
    cn_table(:,1,1) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil
    cn_table(:,1,2) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil
    cn_table(:,1,3) = [77, 86, 91, 94]  ! Poor = fair = good; otherwise residue (class 8) can be considered fair and good condition for bare soil

    ! ==== ROW CROPS (2) ====
    cn_table(:,2,1) = [72, 81, 88, 91]  ! Poor
    cn_table(:,2,3) = [67, 78, 85, 89]  ! Good

    ! ==== SMALL GRAINS (3) ====
    cn_table(:,3,1) = [65, 76, 84, 88]  ! Poor
    cn_table(:,3,3) = [63, 75, 83, 87]  ! Good

    ! ==== CLOSE-SEEDED LEGUMES (4) ====
    cn_table(:,4,1) = [66, 77, 85, 89]  ! Poor
    cn_table(:,4,3) = [58, 72, 81, 85]  ! Good

    ! ==== PASTURE/MEADOW (5) ====
    cn_table(:,5,1) = [68, 79, 86, 89]  ! Poor
    cn_table(:,5,2) = [49, 69, 79, 84]  ! Fair
    cn_table(:,5,3) = [39, 61, 74, 80]  ! Good

    ! ==== WOODS-GRASS COMBO (6) ====
    cn_table(:,6,1) = [57, 73, 82, 86]  ! Poor
    cn_table(:,6,2) = [43, 65, 76, 82]  ! Fair
    cn_table(:,6,3) = [32, 58, 72, 79]  ! Good

    ! ==== RICE PADDY (7) ====

    ! ==== RESIDUE (8) ====
    cn_table(:,8,1) = [76, 85, 90, 93]  ! Poor
    cn_table(:,8,3) = [74, 83, 88, 90]  ! Good

    ! ==== WOODS (9) ====
    cn_table(:,9,1) = [45, 66, 77, 83]  ! Poor
    cn_table(:,9,2) = [36, 60, 73, 79]  ! Fair
    cn_table(:,9,3) = [30, 55, 70, 77]  ! Good
!                     [A , B , C , D ]
end subroutine import_cn_table

end module mod_cn_table