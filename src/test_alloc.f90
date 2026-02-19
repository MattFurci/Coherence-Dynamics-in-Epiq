module m
  implicit none
  real, allocatable :: arr(:)
end module
program test
  use m, only : arr
  implicit none
  real, allocatable :: arr(:)
  allocate(arr(10))
end program
