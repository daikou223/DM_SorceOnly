import numpy as np
from collections import deque
J = 1
D = 0.1
rList = []
for N in range(30,31,3):
    print("start",N)
    UP_NUM = N//2
    DOWN_NUM = N-UP_NUM
    #周期境界ベクトルを取得
    inputFilePath = f"./input/N{N}/List.txt"
    inputFile = open(inputFilePath,"r")
    a,b,c,d = inputFile.readline().split(",")
    inputFile.close()
    #ボンド構造を取得
    bonds = []
    cellGroups = [] 
    bondFilePath = f"./input/N{N}/({a},{b})_({c},{d.replace("\n","")})_N{N}.txt"
    bondFile = open(bondFilePath,"r")
    for i in range(2*N):
        inputline  = bondFile.readline().split()
        bBond,aBond,cof = map(int,inputline)
        bonds.append([bBond,aBond,cof])
    emp = bondFile.readline()
    for i in range(N//3):
        line =  bondFile.readline().split(",")
        cell1,cell2,cell3 = line
        cellGroups.append(list(map(int,[cell1,cell2,cell3.replace("\n","")])))
    bondFile.close()
    #statesを作成する
    states = deque([0])
    for i in range(N):
        for _ in range(len(states)):
            state = states.popleft()
            if i - state.bit_count() < DOWN_NUM:
                states.append(state * 2)
            if state.bit_count() < UP_NUM:
                states.append(state * 2 + 1)
    ALL_STATE_NUM = len(states)
    print("create states")
    #stateとIdを管理
    stateToInd = {}
    for i in range(ALL_STATE_NUM):
        stateToInd[states[i]] = i
    print("create IdToInd")
    #restStateも作成
    reststates = [0]
    for i in range(N-2):
        tmp = []
        for state in reststates:
            if(i-state.bit_count() < DOWN_NUM-1):
                tmp.append(state*2)
            if(state.bit_count() < UP_NUM-1):
                tmp.append(state*2+1)
        reststates = tmp.copy()
    print("create restStates")
    #係数ベクトルを取得
    vecList = []
    vecFilePath = f"./remoteData/output/N{N}vectorResult.txt"
    vecFile = open(vecFilePath,"r")
    for i in range(ALL_STATE_NUM):
        Re,Im = vecFile.readline().split(",")
        Re = float(Re)
        Im = float(Im.replace("\n",""))
        vecList.append(complex(Re,Im))
    print("getVecList")
    vecList = np.array(vecList)
    HV = np.array(vecList*0.25*J*len(bonds))
    Loop = 0
    disp = 0
    for bsite,asite,cof in bonds:
        maxcell = max(asite,bsite)
        mincell = min(asite,bsite)
        mask3 = (1<< mincell)-1
        mask2 = (1<< (maxcell-1))-1-mask3
        mask1 = (1<< (N-2))-1-mask3-mask2
        for rest in reststates:
            maskedNum = ((rest & mask1) << 2) + ((rest & mask2) << 1) + (rest & mask3)
            state = maskedNum + (1<<asite)
            fripstate = maskedNum + (1<<bsite)
            stateInd = stateToInd[state]
            fripStateInd = stateToInd[fripstate]
            HV[stateInd] += -1/2*J*vecList[stateInd]
            HV[fripStateInd] += -1/2*J*vecList[fripStateInd]
            HV[fripStateInd] += (1/2*J-1/2j*cof*D)*vecList[stateInd]
            HV[stateInd] += (1/2*J+1/2j*cof*D)*vecList[fripStateInd]
        Loop += 1
        if(Loop/len(bonds) >= disp):
            print(disp*10,"%")
            disp += 0.1
    r = np.vdot(vecList,HV)
    print(r)
    rList.append(r)
rFile = open("./rList.txt","w")
for i in range(len(rList)):
    rFile.write(i,rList(i))
rFile.close()
