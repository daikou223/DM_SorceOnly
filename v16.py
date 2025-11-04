import numpy as np

#SQの最大固有値を求めるためのプロンプト
for N in range(9,16,3):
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
        bBond,aBond,cof = map(int,bondFile.readline().split())
        bonds.append([bBond,aBond,cof])
    emp = bondFile.readline()
    for i in range(N//3):
        line =  bondFile.readline().split(",")
        cell1,cell2,cell3 = line
        cellGroups.append(list(map(int,[cell1,cell2,cell3.replace("\n","")])))
    bondFile.close()
    #statesを作成する
    states = [0]
    for i in range(N):
        tmp = []
        for state in states:
            if(i-state.bit_count() < DOWN_NUM):
                tmp.append(state*2)
            if(state.bit_count() < UP_NUM):
                tmp.append(state*2+1)
        states = tmp.copy()
    ALL_STATE_NUM = len(states)
    #stateとIdを管理
    stateToInd = {}
    for i in range(ALL_STATE_NUM):
        stateToInd[states[i]] = i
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
    #係数ベクトルを取得
    vecList = []
    vecFilePath = f"./output/N{N}D0.100J1.000vectorResult.txt"
    vecFile = open(vecFilePath,"r")
    for i in range(ALL_STATE_NUM):
        Re,Im = vecFile.readline().split(",")
        Re = float(Re)
        Im = float(Im.replace("\n",""))
        vecList.append(complex(Re,Im))
    #SQを作成
    sq = [[0,0,0],[0,0,0],[0,0,0]]
    for a in range(3):
        for b in range(3):
            for cellI in range(N//3):
                for cellJ in range(N//3):
                    asite = cellGroups[cellI][a]
                    bsite = cellGroups[cellJ][b]
                    if(asite != bsite):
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
                            fripstateInd = stateToInd[fripstate]
                            sq[a][b] += 6/(N**2)*2*(vecList[stateInd].conjugate() * vecList[fripstateInd]).real
    npedSq = np.array(sq)
    eigvals = np.linalg.eigvals(npedSq)
    print(sq)
    print(max(eigvals))


    

        
