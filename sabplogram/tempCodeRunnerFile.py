from fractions import Fraction
import os
        
class Vector():
    def __init__(self,x,y):
        self.x = x
        self.y = y
        self.length = (x**2+y**2+x*y)
    def isToras(self):
        if(self.x % 2 == 0 and self.y % 2 == 0):
            return True
        return False
    def __add__(self,other):
        return Vector(self.x+other.x,self.y+other.y)
    def toString(self):
        return f"({self.x},{self.y})|{self.length}"
        
class Space():
    def __init__(self,vecA,vecB):
        self.vecs = (vecA,vecB)
        self.maxX = max(0,vecA.x,vecB.x,(vecA+vecB).x)
        self.minX = min(0,vecA.x,vecB.x,(vecA+vecB).x)
        self.maxY = max(0,vecA.y,vecB.y,(vecA+vecB).y)
        self.minY = min(0,vecA.y,vecB.y,(vecA+vecB).y)
        self.siteNumber,self.cellPos = self.countSite()
        self.bonds = self.bondsConst()
    #内部のサイトを数える
    def countSite(self):
        siteCountor = 0
        sitePos = {}
        for x in range(self.minX,self.maxX+1):
            for y in range(self.minY,self.maxY+1):
                #そこにサイトがあるかどうか
                if(x % 2 != 1 or y % 2 != 1):
                    if(self.siteIsInner(x,y)):
                        siteCountor += 1
                        sitePos[(x,y)] = siteCountor-1
        return siteCountor,sitePos
    #あるサイトが平行四辺形内部かどうか
    def siteIsInner(self,x,y):
        det = self.vecs[0].x*self.vecs[1].y - self.vecs[1].x*self.vecs[0].y
        if(det == 0):
            return False
        else:
            #cellPos = sA + tB
            s = 1/det*(self.vecs[1].y*x - self.vecs[1].x*y)
            t = 1/det*(-self.vecs[0].y*x + self.vecs[0].x*y)
            if(0 <= s < 1 and 0 <= t < 1):
                return True
            else:
                return False
    #平行四辺形から外れた時に元に戻す
    def MovePos(self,otherCell):
        det = self.vecs[0].x*self.vecs[1].y - self.vecs[1].x*self.vecs[0].y
        s = Fraction((self.vecs[1].y*otherCell.x - self.vecs[1].x*otherCell.y),det)
        t = Fraction((-self.vecs[0].y*otherCell.x + self.vecs[0].x*otherCell.y),det)
        s = s%1
        t = t%1
        return (int(self.vecs[0].x*s + self.vecs[1].x*t),int(self.vecs[0].y*s + self.vecs[1].y*t))
    def bondsConst(self):
        bonds = []
        for sitePos,Cnum in self.cellPos.items():
            site = Site(sitePos[0],sitePos[1])
            for b in site.getBonds():
                bonds.append([Cnum,self.cellPos[self.MovePos(b[0])],b[1]])
        return bonds
    def toString(self):
        return f"{self.vecs[0].toString()}_{self.vecs[1].toString()} > {self.siteNumber}site"
    
class Site():
    def __init__(self,x,y):
        self.x = x
        self.y = y
        self.type = self.typeCons()
        self.subCell = self.subCellCons()
    #砂時計型でのいち
    def typeCons(self):
        if((self.x + self.y) % 2 == 0):
            return "leftButtom"
        elif(self.y % 2 == 1):
            return "center"
        elif(self.x % 2 == 1 and self.y % 4 == 0):
            return "rightButtom"
        elif(self.x % 2 == 1 and self.y % 4 == 2):
            return "leftTop"
        else:
            return "undifine"
    def subCellCons(self):
        if((self.x+self.y)%3 == 0):
            return "a"
        if((self.x+self.y)%3 == 1):
            return "b"
        if((self.x+self.y)%3 == 2):
            return "c"
    def getBonds(self):
        match(self.type):
            case "leftButtom":
                return [[Site(self.x+1,self.y),-1],[Site(self.x,self.y+1),1]]
            case "center":
                return [[Site(self.x-1,self.y-1),1],[Site(self.x,self.y+1),-1]]
            case "rightButtom":
                return [[Site(self.x+1,self.y),1],[Site(self.x-1,self.y-1),-1]]
            case "leftTop":
                return [[Site(self.x+1,self.y),1],[Site(self.x-1,self.y-1),-1]]
        return []
                

    def toString(self):
        return f"({self.x},{self.y}) type = {self.type} subcell = {self.subCell}"



def main():
    target_site = 30
    upperrange = 6
    #フォルダがないとどうしようもないのでなければ作成
    os.makedirs(f'./input/N{target_site}', exist_ok=True)
    #トーラスを組めるベクトルを列挙
    VectorList = []
    for line in range(-2*upperrange,2*upperrange+1,2):
        for row in range(-2*upperrange,2*upperrange+1,2):
            targetVector = Vector(row,line)
            if(targetVector.isToras()):
                VectorList.append(targetVector)
    #各ベクトルの組に対してひし形かつ内部サイト数が等しいかを確認
    spases = []
    for vecA in VectorList:
        for vecB in VectorList:
            targetSpase = Space(vecA,vecB)
            #内部サイト数確認
            if(targetSpase.siteNumber == target_site):
                subCells = {"a":0,"b":0,"c":0}
                for i in targetSpase.cellPos:
                    cell = Site(i[0],i[1])
                    subCells[cell.subCell] += 1
                if(subCells["a"] == subCells["b"] and subCells["a"] == subCells["c"]):
                    spases.append(targetSpase)
                    print(targetSpase.toString())
    print([spases[0].bonds])
    for spase in spases:
        inputFile = open((f'./input/N{target_site}/{(spase.vecs[0].x,spase.vecs[0].y)}_{(spase.vecs[1].x,spase.vecs[1].y)}_N{target_site}.txt').replace(" ",""),"w")
        for b in spase.bonds:
            inputFile.write(f"{b[0]} {b[1]} {b[2]}\n")
        subCells = {"a":[],"b":[],"c":[]}
        for i in spase.cellPos:
            cell = Site(i[0],i[1])
            subCells[cell.subCell].append(spase.cellPos[i[0],i[1]])
        inputFile.write(",".join(map(str,subCells["a"]))+"\n")
        inputFile.write(",".join(map(str,subCells["b"]))+"\n")
        inputFile.write(",".join(map(str,subCells["c"]))+"\n")
        for cp,cn in spase.cellPos.items():
            inputFile.write(f"{cp[0]} {cp[1]} {cn} \n")
        inputFile.close()

   
main()
