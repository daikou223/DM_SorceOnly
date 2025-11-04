program uniqVec
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    !可変部
    real,parameter::J =0.0,D = 1,accuracy = 1e-7
    integer,parameter::maxSearch = 1,DebugP = 6
    integer,parameter::startN = 12,endN = 21
    integer,parameter::startVec = 2
    integer,parameter::vecInd = 1

    !非可変部
    integer::N

    !非可変部
    integer,allocatable::idToInd(:)

    do N = startN,endN,3
        call fileInput(N,vecInd)

    end do

    contains
    subroutine fileInput(N,vecInd)
        integer,intent(in)::N
        integer,intent(in)::vecInd

        !入力用
        character(len = 10)::tmpN
        character(len = 100)::inputPath,vectorPath,statePath,tmpRead
        integer:: t1,t2,t3,t4

        !非可変部
        integer:: cellGroup(N/3,3)

        print *,N," start"
        write(tmpN,'(I2)') N
        inputPath = "./Q0input/N" // trim(adjustl(tmpN)) // "/List.txt"
        open(unit=10, file=inputPath, status="old")
            do vecInd = 1,vecInd
                read(10,'(A)') tmpRead
                read(tmpRead1,*) t1,t2,t3,t4
                write(vectors(vecInd,1,1),'(I5)') t1
                write(vectors(vecInd,1,2),'(I5)') t2
                write(vectors(vecInd,2,1),'(I5)') t3
                write(vectors(vecInd,2,2),'(I5)') t4
            end do
        close(10)
        vectorPath = "(" // trim(adjustl(vectors(vecInd,1,1))) // &
            "," // trim(adjustl(vectors(vecInd,1,2))) // &
            ")_(" // trim(adjustl(vectors(vecInd,2,1))) // &
            "," // trim(adjustl(vectors(vecInd,2,2))) // &
            ")" // "_N" // trim(adjustl(tmpchar)) // ".txt"
        statePath = "./Q0input/N" // trim(adjustl(tmpchar)) // &
            "/" // vectorPath 
        open(unit=10, file=statePath, status="old")
            !結合情報
            do bondInd = 1,bond_Num
                read(10,'(A)') tmpRead1
                read(tmpRead1,*) beforeSite,afterSite,mod
                Bonds(bondInd,1) = beforeSite
                Bonds(bondInd,2) = afterSite
                Bonds(bondInd,3) = mod
            end do
            !セルの情報
            do GroupInd = 1,N/3
                read(10,'(A)') tmpRead1
                read(tmpRead1,*) cell1,cell2,cell3
                cellGroup(GroupInd,1) = cell1
                cellGroup(GroupInd,2) = cell2
                cellGroup(GroupInd,3) = cell3
            end do
        close(10)
    end subroutine
end program