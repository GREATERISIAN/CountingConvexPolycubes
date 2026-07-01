#fixed convex polycube: in progress!
from itertools import  groupby, chain
from operator import itemgetter
from sys import argv
from array import array
import numpy as np

def concat_map(func, it):
    return list(chain.from_iterable(map(func, it)))

def minima(poly):
    """Finds the min x and y coordiate of a Polyomino."""
    return (min(pt[0] for pt in poly), min(pt[1] for pt in poly),min(pt[2] for pt in poly))

def translate_to_origin(poly):
    (minx, miny, minz) = minima(poly)
    return [(x - minx, y - miny,z-minz) for (x, y,z) in poly]
def flipx(poly):
    (x,y,z)=poly
    return (-x,y,z)
def flipy(poly):
    (x,y,z)=poly
    return (x,-y,z)
def flipz(poly):
    (x,y,z)=poly
    return (x,y,-z)
def xzy(poly):
    (x,y,z)=poly
    return (x,z,y)
def yxz(poly):
    (x,y,z)=poly
    return (y,x,z)
def yzx(poly):
    (x,y,z)=poly
    return (y,z,x)
def zxy(poly):
    (x,y,z)=poly
    return (z,x,y)
def zyx(poly):
    (x,y,z)=poly
    return (z,y,x)

def rotations_and_reflections(poly):
    #print(poly)
    return [poly]
            
    """All the plane symmetries of a rectangular region."""

def canonical(poly):
    return min(sorted(translate_to_origin(pl)) for pl in rotations_and_reflections(poly))

def unique(lst):
    lst = [pol for pol in lst if pol!=[]]
    lst.sort()
    return map(next, map(itemgetter(1), groupby(lst)))

# All four points in Von Neumann neighborhood.
#contiguous = lambda x, y: [(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)]
def contiguous(q):

    (x, y, z) = q
    return [(x + 1, y,z), (x, y + 1,z),(x,y,z+1), (x-1,y,z),(x,y,z-1)]

def new_points(poly):
    """Finds all distinct points that can be added to a Polyomino."""
    #print([pt for pt in poly])

    #print([pt for pt in concat_map(contiguous, poly)])
    return unique([pt for pt in concat_map(contiguous, poly) if pt not in poly])

def new_polys(poly):
    return unique([canonical(poly + [pt]) for pt in new_points(poly)])

monomino = [(0, 0,0)]
monominoes = [monomino]
def returnblank(num):
  returnable=[]
  #for i in range(0,num):
  #  returnable.append((0,0,i))
  return returnable


def convexscan(poly0,a,b,c):
  #print("Starting Scan! (a,b,c):"+str((a,b,c)))
  #print(poly0)
  i=-1
  j=-1
  num = len(poly0)
  #print(num)

  matched=True
  oldmax=2**1000
  oldmin=0
  max=2**1000
  min = 0
  for pt in poly0:
    #print(pt)
    #print(pt[a])
    #print(pt[b])
    #print(pt[c])
    #print(i)
    #print(j)
    #print(matched)
   #
    #print(pt)
    if pt[a]>i:
      if(not matched):
          #print((a,b,c))
          #print("i"+str(i))
          #print("j"+str(j))
          #print(poly0)
          #print("unmatched")
          return False
      i=pt[a]
      j=pt[b]
      min=pt[c]
      max=pt[c]
      matched=True
      oldmin=0
      oldmax=2**1000

    else:
      if pt[b]==j+1:
        
        if(not matched):
          #print((a,b,c))
          #print("i"+str(i))
          #print("j"+str(j))
          #print(poly0)
          #print("unmatched")
          return False
        else:
          #print("Matched now False!")
          j=j+1
          matched=False
          oldmin=min
          oldmax=max
          min=pt[c]
          max=pt[c]
          if(not matched and pt[c]>=oldmin and pt[c]<=oldmax):
            #print("Matched true from beginning!")
            matched=True
      elif pt[b]!=j:
        #print(poly0)
        #print("nonconvex-failed connected plane")
        return returnblank(len(poly0))
      else:
        if(pt[c]>max+1):
          #print((a,b,c))
          #print("i: "+str(i))
          #print("j: "+str(j))
          #print("pt: "+str(pt))
          #print("pt c:"+str(pt[c]))
          #print("max: "+str(max))
          #print("min: "+str(min))
          #print(poly0)
          #print("line broken")
          return False
        max=pt[c]
        if(not matched and pt[c]>=oldmin and pt[c]<=oldmax):
          #print("Matched now true!")
          matched=True
  if(not matched):
    #print((a,b,c))
    #print("i"+str(i))
    #print("j"+str(j))
    #print(poly0)
    #print("unmatched")
    return False
  return True

def convex(poly):
  min_pt = minima(poly)
  max_pt = (max(p[0] for p in poly), max(p[1] for p in poly),max(p[2] for p in poly))

  poly0=sorted(poly, key=lambda p:p[2])

  poly0=sorted(poly0, key=lambda p:p[0])
  if not convexscan(poly0,0,2,1):
    return False

  poly0=sorted(poly0, key=lambda p:p[1])
  if not convexscan(poly0,1,0,2):
    return False

 
  poly0=sorted(poly0, key=lambda p:p[2])

  if not convexscan(poly0,2,1,0):
    return False

  poly0=sorted(poly0, key=lambda p:p[1])

  if not convexscan(poly0,1,2,0):
    return False

  poly0=sorted(poly0, key=lambda p:p[0])

  if not convexscan(poly0,0,1,2):
    return False
  poly0=sorted(poly0, key=lambda p:p[2])

  if not convexscan(poly0, 2,0,1):
    return False
  return True


def rank(n):
    """Generates polyominoes of rank n recursively."""
    assert n >= 0
    if n == 0: return []
    if n == 1: return monominoes
    return unique(concat_map(new_polys, rank(n - 1)))

def text_representation(poly):
    """Generates a textual representation of a Polyomino."""
    min_pt = minima(poly)
    max_pt = (max(p[0] for p in poly), max(p[1] for p in poly),max(p[2] for p in poly))
    table = [array('u', ' ') * (max_pt[1] - min_pt[1] + 1)
             for _ in range(max_pt[0] - min_pt[0] + 1)]
    for pt in poly:
        table[pt[0] - min_pt[0]][pt[1] - min_pt[1]] = '#'
    return "\n".join(row.tounicode() for row in table)
def opts(poly):

  #print(poly)
  
  max=poly[-1]
  staircase=True
  a=[]
  for pt in poly:
     if(pt[0]+pt[1]+pt[2]==len(a)):
        a.append(1)
     else:
      a[pt[0]+pt[1]+pt[2]]+=1
     if pt[0]>max[0] or pt[1]>max[1] or pt[2]>max[2]:
        staircase=False

  #print(a)
  thickstaircase=(staircase and a[1:-1].count(1)==0)
  return staircase, thickstaircase
def main():
    
    for n in range(10,15):
      
      print("n: "+str(n))
      staircase=0
      thickstaircase=0
      convexps=0
      a=list(rank(n))
      for poly in a:
        if(convex(poly)):
          convexps=convexps+1
      print([len(list(rank(n)))])
      print("convex "+str(convexps))
      
    #for i in range(len(list(rank(5)))):
    #   print(i)
    #   print(list(rank(5))[i])

    #for poly in rank(n):
    #    print (text_representation(poly), "\n")
print(returnblank(7))

#print(convex([(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 1, 0), (1,0,1), (1, 1, 1)]))
#print(opts([(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 1, 0), (1,0,1), (1, 1, 1)]))
main()
