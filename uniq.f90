program baseEnegy
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none


    !可変部
    real,parameter::J =1,D = 0.5,accuracy = 1e-5,DebugP = 9
    integer,parameter::maxSearch = 1
    integer,parameter::startN = 12,endN = 27
    integer,parameter::startVec = 1

    !非可変部
    integer::N
    integer::bond_Num 

    !非可変部-file
    character(len = 100)::inputPath,statePath,vectorPath,SQFilePath
    character(len = 100)::tmpChar,tmpRead1
    character(len = 10)::vectors(maxSearch,2,2)
    integer:: t1,t2,t3,t4,beforeSite,afterSite,mod
    character(len=50) :: strN, strJ, strD

    !非可変部-main
    integer,allocatable::states(:)
    integer,allocatable::Bonds(:,:)
    integer::ALL_STATE_NUM
    real::vecDataNorm
    integer:: restStatesNum
    integer, allocatable :: restStates(:)
    complex(8), allocatable::vecData(:)
    real,allocatable::railyDivs(:),vals(:)

    !非可変部-raily
    integer,parameter::maxloops = 3000
    integer::railyLoop,restStatesInd
    complex(8),allocatable::newVecData(:),beforeNablas(:)
    integer::maxSite,minSite,attenuCount
    integer::stateInd,fripStateInd
    real::railyDiv,nablaRNorm,nextVecDataNorm,attenuation,beforeRaily,beforeNabla
    real(8)::TargetEnegy,alpha
    integer:: state, fripState, maxMask, minMask, restMask
    integer::mask,key,upperUseKey

    !非可変部-乱数
    real :: a,b,rand

    !非可変部-chash
    integer,allocatable::nCr(:,:)
    integer,allocatable::idToInd(:)
    integer,parameter::collapseList(55) =  [ 527744199 , 956575440, 496739444,670680204,111485899,530512614,&
     147420730, 970446391, 331698202, 571882804, 242025422, 864200478, 961745359, 755734019, &
     503753589, 381178730, 902675107, 351434920, 489318112, 539076824, 294007524, 34155980, &
     692702580, 601487816, 623492890, 686261039, 883346590, 1066239057, 1054396908, 621034762,&
      1037879269, 196138108, 979317313, 133899874, 206149928, 954313712, 74069865, 90810165, &
      700190095, 109179671, 843423738, 526934554, 425697326, 444232068, 545474910, 684040096,&
       1027339630, 1006583862, 690409966, 631407572, 537654983, 158950028, 566370613, 628623012, 412664663]

    !非可変部-tmp変数
    integer::tmpBeforeStatesCounter,tmpStatesCounter
    integer,allocatable::tmpStates(:,:),tmpBeforeStates(:,:)

    !非可変部-loop
    integer::l1,l2,l3,UP_NUM,DOWN_NUM,vecInd,bondInd,tmpBeforeStatesInd

    !非可変部-debug
    integer::testnum,beforeInd,afterInd
    complex,allocatable::testVec(:),testInitVec(:)

    !非可変部-SQ
    integer,allocatable :: cellGroup(:,:)
    real(8) :: enegys(10)
    integer :: cell1,cell2,cell3,GroupInd
    integer :: cellI,cellJ,siteA,siteB
    integer :: asite,bsite
    real(8) :: xNorm,yNorm
    complex(8)::SqDiv,x(3),y(3),SQ(3,3),sqs(10),tmpsq

    !処理はじめ**************************************
    !周期境界条件List.txtから取得
    do N = startN,endN,3
        allocate(idToInd(0:2**(N-2)-1))
        bond_Num = 2*N
        allocate(vals(N))
        allocate(railyDivs(N))
        allocate(nCr(0:N,0:N))
        allocate(Bonds(bond_Num,3))
        print *,N," start"
        write(tmpChar,'(I2)') N
        inputPath = "./Q0input/N" // trim(adjustl(tmpchar)) // "/List.txt"
        open(unit=10, file=inputPath, status="old")
            do vecInd = 1,maxSearch
                read(10,'(A)') tmpRead1
                read(tmpRead1,*) t1,t2,t3,t4
                write(vectors(vecInd,1,1),'(I5)') t1
                write(vectors(vecInd,1,2),'(I5)') t2
                write(vectors(vecInd,2,1),'(I5)') t3
                write(vectors(vecInd,2,2),'(I5)') t4
            end do
        close(10)
        !上記で取得できたものうちいい周期境界に対して計算を行う
        do vecInd = startVec,maxSearch
            print *,vectors(vecInd,:,:)
            !結合の状態を取得
            vectorPath = "(" // trim(adjustl(vectors(vecInd,1,1))) // &
                        "," // trim(adjustl(vectors(vecInd,1,2))) // &
                        ")_(" // trim(adjustl(vectors(vecInd,2,1))) // &
                        "," // trim(adjustl(vectors(vecInd,2,2))) // &
                        ")" // "_N" // trim(adjustl(tmpchar)) // ".txt"
            statePath = "./Q0input/N" // trim(adjustl(tmpchar)) // &
                        "/" // vectorPath 
            if(allocated(cellGroup))deallocate(cellGroup)
            allocate(cellGroup(N/3,3))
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
            !nCrを作る（パスカルの三角形）.
            nCr(0,0) = 1
            do l1 = 1,N
                nCr(l1,0) = 1
                nCr(l1,l1) = 1
                do l2 = 1,l1-1
                    nCr(l1,l2) = nCr(l1-1,l2-1) + nCr(l1-1,l2)
                end do
            end do
            UP_NUM = N/2
            print *,"UP_NUM = ",UP_NUM
            DOWN_NUM = N-UP_NUM
            !ベクトルの大きさを作る
            ALL_STATE_NUM = nCr(N,UP_NUM)
            print *,"HamilSize ",ALL_STATE_NUM
            !全状態,残状態を作る
            if (allocated(tmpStates)) deallocate(tmpStates)
            allocate(tmpStates(ALL_STATE_NUM,2))
            if (allocated(tmpBeforeStates)) deallocate(tmpBeforeStates)
            allocate(tmpBeforeStates(ALL_STATE_NUM,2))
            if (allocated(states)) deallocate(states)
            allocate(states(ALL_STATE_NUM))
            !幅優先を再起じゃなく書く
            tmpBeforeStates(1,:) = [0, 0]
            tmpBeforeStatesCounter = 1
            do l1 = 1,N
                !それぞれに対して、上限下限に引っかかってないなら
                !1,0を追加したもの追加
                tmpStatesCounter = 0 !tmpStateのサイズを持っておく
                do tmpBeforeStatesInd = 1,tmpBeforeStatesCounter
                    if(tmpBeforeStates(tmpBeforeStatesInd,2) > l1 +UP_NUM -N -1) then 
                        !末尾に0を足す(つまりは2倍)で1の数は変わらない
                        tmpStatesCounter = tmpStatesCounter + 1
                        tmpStates(tmpStatesCounter,1) = tmpBeforeStates(tmpBeforeStatesInd,1)*2
                        tmpStates(tmpStatesCounter,2) = tmpBeforeStates(tmpBeforeStatesInd,2)
                    end if
                    if(tmpBeforeStates(tmpBeforeStatesInd,2)  < UP_NUM) then 
                        !末尾に1を足す
                        tmpStatesCounter = tmpStatesCounter + 1
                        tmpStates(tmpStatesCounter,1) = tmpBeforeStates(tmpBeforeStatesInd,1)*2+1
                        tmpStates(tmpStatesCounter,2) = tmpBeforeStates(tmpBeforeStatesInd,2)+1
                    end if
                end do
                tmpBeforeStates = tmpStates
                tmpBeforeStatesCounter = tmpStatesCounter
            end do
            !stateのどこにいるかの仮想配列
            idToInd(:) = -1
            upperUseKey = 0
            do l1 = 1,ALL_STATE_NUM
                states(l1) = tmpStates(l1,1) 
                key = ishft(states(l1),-2)
                mask = ishft(1,N-2)-1
                do L2 = 1,size(collapseList)
                    if(idToInd(key) > 0) then
                        key = ieor(ishft(states(l1),-2),iand(mask,collapseList(L2)))
                    else 
                        exit
                    end if
                end do
                if (l2-1 == size(collapseList))then
                    print *,"key wither"
                    print *,testvec(100)
                end if
                idToInd(key) = l1
            end do
            print *,"created state"
            !残状態を作る
            restStatesNum = nCr(N-2,UP_NUM-1)
            if (allocated(tmpStates)) deallocate(tmpStates)
            allocate(tmpStates(restStatesNum,2))
            if (allocated(tmpBeforeStates)) deallocate(tmpBeforeStates)
            allocate(tmpBeforeStates(restStatesNum,2))
            if (allocated(restStates)) deallocate(restStates)
            allocate(restStates(restStatesNum))
            !幅優先を再起じゃなく書く
            tmpBeforeStates(1,:) = [0, 0]
            tmpBeforeStatesCounter = 1
            do l1 = 1,N-2
                !それぞれに対して、上限下限に引っかかってないなら
                !1,0を追加したもの追加
                tmpStatesCounter = 0 !tmpStateのサイズを持っておく
                do tmpBeforeStatesInd = 1,tmpBeforeStatesCounter
                    if(tmpStatesCounter+1 > restStatesNum)then
                        print *,"ここ"
                    end if
                    if(tmpBeforeStates(tmpBeforeStatesInd,2) > l1 +(UP_NUM-1) -(N-2) -1) then 
                        !末尾に0を足す(つまりは2倍)で1の数は変わらない
                        tmpStatesCounter = tmpStatesCounter + 1
                        tmpStates(tmpStatesCounter,1) = tmpBeforeStates(tmpBeforeStatesInd,1)*2
                        tmpStates(tmpStatesCounter,2) = tmpBeforeStates(tmpBeforeStatesInd,2)
                    end if
                    if(tmpBeforeStates(tmpBeforeStatesInd,2)  < (UP_NUM-1)) then 
                        !末尾に1を足す
                        tmpStatesCounter = tmpStatesCounter + 1
                        tmpStates(tmpStatesCounter,1) = tmpBeforeStates(tmpBeforeStatesInd,1)*2+1
                        tmpStates(tmpStatesCounter,2) = tmpBeforeStates(tmpBeforeStatesInd,2)+1
                    end if
                end do
                tmpBeforeStates = tmpStates
                tmpBeforeStatesCounter = tmpStatesCounter
            end do

            do l1 = 1,restStatesNum
                restStates(l1) = tmpStates(l1,1) 
            end do
            print *,"created reststate"
            !ランダムなベクトルを生成
            vecDataNorm = 0
            call random_seed()
            if (allocated(vecData)) deallocate(vecData)
            allocate(vecData(ALL_STATE_NUM))
            do L1 = 1,ALL_STATE_NUM
                call random_number(a)
                call random_number(b)
                vecData(L1) = cmplx(a - 0.5d0, b - 0.5d0, kind=8)
                vecDataNorm = vecDataNorm + (a-0.5)**2+(b-0.5)**2
            end do
            vecData = vecData/sqrt(vecdataNorm)
            print *,"start raily"
            !レイリー商反復
            attenuCount = 1
            beforeRaily = 1000
            TargetEnegy = -J*N/2.0+N*(J**2+D**2)**0.5 
            alpha = 2.0
            do railyLoop = 1,maxLoops
                newVecData = (J/4.0) * bond_Num * vecData
                do bondInd = 1,bond_Num
                    !結合の情報を取得
                    beforeSite = Bonds(bondInd,1)
                    afterSite = Bonds(bondInd,2)
                    mod = Bonds(bondInd,3)
                    !minSiteの影響で一つずれるから
                    maxSite = max(beforeSite,aftersite)-1
                    minSite = min(beforeSite,aftersite)
                    !入れ込むためのマスク
                    restMask = (ishft(1,minSite))-1
                    minMask = (ishft(1,maxSite))-1-restMask
                    maxMask = (ishft(1,N-2))-1-minMask-restmask
                    do restStatesInd = 1,restStatesNum
                        !実際の入れ込み
                        state = iand(restStates(restStatesInd),maxMask)*4 + iand(restStates(restStatesInd),minMask)*2 +&
                        iand(restStates(restStatesInd),restMask)
                        state = ibset(state,beforeSite)
                        fripState = iand(restStates(restStatesInd),maxMask)*4 + iand(restStates(restStatesInd),minMask)*2 +&
                        iand(restStates(restStatesInd),restMask)
                        fripstate = ibset(fripState,afterSite)
                        !まずはstateのほうから
                        mask = (ishft(1,N-2))-1
                        key = (ishft(state,-2))
                        do l1 = 1,size(collapseList)
                            if(States(idToInd(key)) == state) then
                                exit
                            else
                                key = ieor(ishft(state,-2),iand(mask,collapseList(L1)))
                            end if
                        end do 
                        stateInd = idToInd(key)
                        !fripstateのほう
                        key = (ishft(fripState,-2))
                        do l1 = 1,size(collapseList)
                            if(States(idToInd(key)) == fripState) then
                                exit
                            else
                                key = ieor(ishft(fripState,-2),iand(mask,collapseList(L1)))
                            end if
                        end do 
                        fripStateInd = idToInd(key)
                        if(stateInd < 1 .or. stateInd > ALL_STATE_NUM .or. fripStateInd < 1 .or. &
                            fripStateInd > ALL_STATE_NUM) then
                            print *,stateInd,fripStateInd,state,fripState
                        end if
                        !行列演算をする
                        newVecData(stateInd)     = newVecData(stateInd)-0.5 * J * vecData(stateInd)
                        newVecData(fripStateInd) = newVecData(fripStateInd)-0.5 * J * vecData(fripStateInd)
                        newVecData(stateInd)    = newVecData(stateInd) + &
                            (cmplx(0.5 * J , +0.5 *mod*D)) * vecData(fripStateInd)
                        newVecData(fripStateInd) = newVecData(fripStateInd) + &
                            (cmplx(0.5 * J ,- 0.5 * mod * D)) * vecData(stateInd)
                    end do
                    !ボンド固定、のこりのstateで回し終わり
                end do
                !ボンド動かし終わり
                !レイリー商の計算
                railyDiv = 0
                Do l1 = 1,ALL_STATE_NUM
                    railyDiv = railyDiv + conjg(vecData(l1))*newVecData(l1)
                end Do
                !残差ベクトルのノルム
                nablaRNorm = 0
                Do l1 = 1,ALL_STATE_NUM
                    nablaRNorm = nablaRNorm + abs(newVecData(l1)-railyDiv*vecData(l1))**2
                end Do
                nablaRNorm = sqrt(nablaRNorm)
                attenuation = alpha/(TargetEnegy-railyDiv)
                if(beforeNabla-nablaRNorm < 1e-8 .and. railyLoop /= 1 .and. nablaRNorm < 0.01*N)then
                    alpha = alpha *0.98
                end if
                if(alpha < accuracy)then
                    print *,""
                    print *,"debugParsent:",ALL_STATE_NUM/(10.0**DebugP)
                    print *,"attenuation",attenuation
                    print *,"Current UP_NUM = ",UP_NUM
                    print *,"number",railyLoop
                    print *,"Enegy is",railyDiv
                    print *,"norm ",nablaRNorm
                    print *,"deltaNabla",beforeNabla-nablaRNorm
                    print *,"alpha:",alpha
                    railydivs(UP_NUM) = railyDiv
                    exit
                end if
                call random_number(rand) 
                if(rand < ALL_STATE_NUM/(10.0**DebugP) .or. railyLoop == 1)then
                    print *,""
                    print *,"N:",N," J:",J," D:",D
                    print *,"debugParsent:",ALL_STATE_NUM/(10.0**DebugP)
                    print *,"attenuation",attenuation
                    print *,"Current UP_NUM = ",UP_NUM
                    print *,"number",railyLoop
                    print *,"Enegy is",railyDiv
                    print *,"norm ",nablaRNorm
                    print *,"deltaNabla",beforeNabla-nablaRNorm
                    print *,"alpha:",alpha
                end if 
                beforeNabla = nablaRNorm
                !ベクトルを更新し正規化
                nextVecDataNorm = 0
                do l1 = 1,ALL_STATE_NUM
                    vecData(l1) = vecData(l1) - attenuation*(newVecData(l1)-railyDiv*vecData(l1))
                    nextVecDataNorm = nextVecDataNorm + abs(vecData(l1))**2
                end do
                !正規化
                vecData = vecData / sqrt(nextVecDataNorm)
            end do
            !レイリー商反復の終了
            !最後までいった場合はその時のノルムを返却
            print *,railyLoop
            railyDivs(UP_NUM) = railyDiv
        end do
        enegys(N/3) = railyDiv
        print *,"enegys:",railyDivs
        write(tmpChar,'(I2)') N
        write(strJ,'(F6.3)') J
        write(strD,'(F6.3)') D
        print *,"start SQ"
        SQ(:,:) = 0
        print *,cellGroup(:,1)
        print *,cellGroup(:,2)
        print *,cellGroup(:,3)
        tmpsq = 0
        do siteA = 1,3
            do siteB = 1,3
                do cellI = 1,N/3
                    do cellJ = 1,N/3
                        asite = cellGroup(cellI,siteA)
                        bsite = cellGroup(cellJ,siteB)
                        if(asite /= bsite)then
                            maxSite = max(asite,bsite)-1
                            minSite = min(asite,bsite)
                            !入れ込むためのマスク
                            restMask = (ishft(1,minSite))-1
                            minMask = (ishft(1,maxSite))-1-restMask
                            maxMask = (ishft(1,N-2))-1-minMask-restMask
                            do restStatesInd = 1,restStatesNum
                                !実際の入れ込み
                                state = iand(restStates(reststatesInd),maxMask)*4 + &
                                iand(restStates(reststatesInd),minMask)*2 +&
                                iand(restStates(reststatesInd),restMask)
                                state = ibset(state,asite)
                                fripState = iand(restStates(reststatesInd),maxMask)*4 + &
                                iand(restStates(reststatesInd),minMask)*2 +&
                                iand(restStates(reststatesInd),restMask)
                                fripstate = ibset(fripState,bsite)
                                !インデックスの特定.
                                !まずはstateのほうから
                                mask = (ishft(1,N-2))-1
                                key = (ishft(state,-2))
                                do l1 = 1,size(collapseList)
                                    if(States(idToInd(key)) == state) then
                                        exit
                                    else
                                        key = ieor(ishft(state,-2),iand(mask,collapseList(L1)))
                                    end if
                                end do 
                                stateInd = idToInd(key)
                                if(stateInd == -1 .or. States(stateInd) /= state) then
                                    print *,"invaldState:",state,asite,bsite,reststates(restStatesInd)
                                    testVec(100) = 1
                                end if
                                !fripstateのほう
                                key = (ishft(fripState,-2))
                                do l1 = 1,size(collapseList)
                                    if(States(idToInd(key)) == fripState) then
                                        exit
                                    else
                                        key = ieor(ishft(fripState,-2),iand(mask,collapseList(L1)))
                                    end if
                                end do 
                                fripStateInd = idToInd(key)
                                if(fripStateInd == -1 .or. States(fripStateInd) /= fripState) then
                                    print *,"invaldState:",fripState,asite,bsite,reststates(restStatesInd)
                                    testVec(100) = 1
                                end if
                                if(stateInd > ALL_STATE_NUM .or. fripStateInd > ALL_STATE_NUM)then
                                 print*,"invaild State"
                                end if
                                tmpsq =  tmpsq + 6.0d0/(dble(N)**2) *(conjg(vecData(stateInd)) *&
                                 vecData(fripStateInd)+conjg(vecData(fripStateInd)) * vecData(stateInd))
                                if(REAL(tmpsq) *100 > REAL(sq(siteA,siteB)))then
                                    sq(siteA,siteB) = sq(siteA,siteB) +tmpsq
                                tmpsq = 0
                                end if
                            end do 
                        else if(asite == bsite) then
                            sq(siteA,siteB) = sq(siteA,siteB) + 6.0d0/(dble(N)**2)
                        end if
                    end do
                end do
                sq(siteA,siteB) = sq(siteA,siteB) +tmpsq
                tmpsq = 0
            end do
        end do
        print *,SQ
        call random_seed()
        do L1 = 1,3
            call random_number(a)
            call random_number(b)
            x(L1) = cmplx(a - 0.5d0, b - 0.5d0, kind=8)
            xNorm = xNorm + (a-0.5)**2+(b-0.5)**2
        end do
        xNorm = sqrt(xNorm)
        x(1) = x(1)/xNorm
        x(2) = x(2)/xNorm
        x(3) = x(3)/xNorm
        attenuation = 0.15/3
        do l1 = 1,maxloops
            y(:) = 0.0
            do l2 = 1,3
                do l3 = 1,3
                    y(l2) = y(l2) + SQ(l2,l3)*x(l3)
                end do
            end do
            SqDiv = 0
            do l2 = 1,3
                SqDiv = SqDiv + x(l2)*y(l2)
            end do       
            do l2 = 1,3
                yNorm = (y(l2)-SqDiv*x(l2))*(y(l2)-SqDiv*x(l2))
                x(l2) = x(l2) +attenuation*(y(l2)-SqDiv*x(l2))
            end do
            yNorm = sqrt(yNorm)
            if(yNorm <= 0.00001)then
                exit
            end if
            xNorm = sqrt(x(1)*x(1)+x(2)*x(2)+x(3)*x(3))
            x(1) = x(1)/xNorm
            x(2) = x(2)/xNorm
            x(3) = x(3)/xNorm
        end do
        print*,SqDiv
        SQs(N/3) = SqDiv
        if (allocated(vals))      deallocate(vals)
        if (allocated(railyDivs)) deallocate(railyDivs)
        if (allocated(nCr))       deallocate(nCr)
        if (allocated(idToInd))   deallocate(idToInd)
        if (allocated(Bonds))     deallocate(Bonds)
        if (allocated(beforeNablas))     deallocate(beforeNablas)
    end do
    SQFilePath ="./Q0output/" // &
    "D" // trim(adjustl(strD)) //&
    "J" // trim(adjustl(strJ)) //&
    "SQ.txt"
    open(unit=10, file=SQFilePath, status="replace", action="write")
        do l1 = 1,10
            write(10,'(F19.16)') enegys(l1)
        end do
        do l1 = 1,10
            write(10,'(F19.16)') REAL(sqs(l1))
        end do
    close(10)
    print *,"passed"

end program baseEnegy
