import copy
import time
init=0
#for most of the polyomino, each row is recorded with (x1, x2,y,z), while each strata is a set of terms in the list. here, y and z are the y and z coordinates, while x1 and x2 record the beginning and end points of the row. for example, the monocube will be [[(0,1,0,0)]], while a docube might be [[(0,2,0,0)]], [[(0,1,0,0), (0,1,1,0)] ] , or [[(0,1,0,0)],[(0,1,0,1)]]
#we recurse through possible rows, taking each row as possible if the stratum remains a convex polyomino and the x,z plane polyomino remains a convex polyomino. the x,z plane, and whether all planes in fact are matched, we find in retrospect. 
def minima(poly):
    """Finds the min x and y coordiate of a Polycube."""
    return (min(pt[0] for pt in poly), min(pt[1] for pt in poly),min(pt[2] for pt in poly))


def formatone(forwardlist): 
  """Converts a list of lines to a list of points."""
  lastforlist=[]
  for list1 in forwardlist:
    for list2 in list1:
      for x in range(list2[0],list2[1]):
        lastforlist.append([x,list2[2],list2[3]])
  return lastforlist
def convexscan(poly0,a,b,c): 
  """checks if a given polycube, presented as a list of points ordered in dimensions a, then b, then c, is composed of polyominoes perpendicular to a which are convex along b."""
  i=-1#the current plane
  j=-1#the current line
  num = len(poly0)#Number of Cells
  matched=True #If there is a gap between the current line, as read so far, and the previous line in the same plane. 
  oldmax=2**1000#max of previous line.
  oldmin=0#minimum of previous line.
  max=2**1000#max of current line.
  min = 0#min of current line.
  for pt in poly0:
    if pt[a]>i: #if we are going to traverse to a new plane.
      if(not matched): #if there is a gap between the current and previous line in the same plane. 
          return False
      i=pt[a]
      j=pt[b]
      min=pt[c]
      max=pt[c]
      matched=True
      oldmin=0
      oldmax=2**1000

    else:
      if pt[b]==j+1:#if we are going to traverse to the next line over
        if(not matched):#if there is a gap between the current and previous line in the same plane. 
          return False
        else:
          j=j+1
          matched=False
          oldmin=min
          oldmax=max
          min=pt[c]
          max=pt[c]
          if(not matched and pt[c]>=oldmin and pt[c]<=oldmax):
            matched=True
      elif pt[b]!=j:#if there is a gap between successive lines in the same plane. 
        return False
      else:#if we are in the same line. 
        if(pt[c]>max+1):# if there is a gap within a line:
          return False
        max=pt[c]
        if(not matched and pt[c]>=oldmin and pt[c]<=oldmax): #if we find that a gap between lines has been closed.
          matched=True
  if(not matched):#if there is a gap between the current and previous line in the same plane. 
    return False
  return True

def convex(poly):
  """finds if a polycube, presented as a list of points, is convex. It does this by sorting in every pair of directions, and finding if, along each pair of dimensions, the polycube is composed of second-dimensionally convex polyominoes perpendicular to the first dimension."""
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
def convexcheck(forwardlist):
  """Reformat the polycube representation from a list of lines to a list of points, then checks if the  list of cubes is convex."""

  poly=formatone(forwardlist)
  return convex(poly)



def findnewstartpoints(inx1,inx2,topcur, bottomcur,left):
  """given the start and end of the line inward of a given line (inx1 and inx2), whether the top and bottom lines can expand or must contract, and how many cells remain to be placed, generate the minimum and maximum highest and lowest placings of cells along that line."""
  maxx1=inx2-1 #start the line, at most, where the line inward ended
  minx1=inx1 #because this is directed, start it at least where the line inward  began. 
  minx2=inx1+1#end the line, at shortest, with the end of the first cell of the line inward
  maxx2=inx2+left#end the line, at longest, after placing all cells following the end of the last cell of the line inward
  if not topcur: # if the current x,z plane has had its top line start contracting downwards
    maxx2=min(maxx2,inx2) #don't allow it to increase again.
  return(minx1, maxx1, minx2, maxx2)

def newstart(left,y,z,startlist,end,ymax, forwardlist,toplist, bottomlist): 
  """Generate first columns of strata as part of a recursion which generates all plausibly-convex polyominoes, restricting within strata and on each y=i."""
  if(left<0):
    raise Exception
  if(left==0):#if all cells have been placed. 
    if(convexcheck(forwardlist)):#if the polycube is convex
      opt=opts(formatone(forwardlist))#finds if the polycube is staircase and thick staircase. 
      return (1,opt[0]==True,opt[1]==True)#convex, staircase, thick staircase respectively
    else:#if nonconvex
      return (0,0,0)
  countp=0 #number of convex directed polycubes from this recursion.
  counts=0#number of staircase directed polycubes from this recursion
  countt=0#number of thick staircase directed polycubes from this recursion. 
  #ourlists=[]
  inx1, inx2,oldy,oldz=forwardlist[z-1][y-startlist[z-1]]#These are the beginning, end, and y and z coordinates of the lines inward of the one being placed. 
  topcur=toplist[y]#is the sequence of the top lines of the  polyomino consisting of the lines inwards of the one being placed non-decreasing?
  bottomcur=bottomlist[y]#is the sequence of the bottom lines of the  polyomino consisting of the lines inwards of the one being placed non-increasing?
  minx1, maxx1, minx2, maxx2=findnewstartpoints(inx1,inx2,topcur, bottomcur,left)#find the minimum and maximum starts and end of the first line. 
  forwardlist=forwardlist.copy()
  forwardlist.append([])#starting a new stratum
  startlist.append(y)#stratum begins with this value of y
  for nextx1 in range(minx1, maxx1+1):#iterate through possible starts to the polycube on this line
      for nextx2 in range(max(minx2, nextx1+1), min(maxx2,nextx1+left)+1): #iterate through possible ends to the polycube on this line.
        toplist[y]=topcur and nextx2>=inx2 #the sequence of the top lines of the  polyomino consisting of the lines inwards of the one being placed continues to be non-decreasing if it already was and this is not a decrease
        bottomlist[y]=bottomcur and nextx1<=inx1#the sequence of the bottom lines of the  polyomino consisting of the lines inwards of the one being placed continues to be non-increasing if it already was and this is not an increase
        theircountp,theircounts, theircountt =countdirectedconvexpolycubes(nextx1, nextx2, True, True,left,y,z,startlist,end, ymax, copy.deepcopy(forwardlist),toplist, bottomlist ) #recurse with this choice of the first line.
        countp=countp+theircountp #add number ofnumber of convex directed polycubes.
        counts=counts+theircounts #number of convex staircase polycubes.
        countt=countt+theircountt #number of thick convex staircase polycubes. 
        #for theirlist in theirlists:
                #ourlists.append(theirlist)
  return (countp, counts, countt)

def findminandpointsz0(x1,x2, topexpanding, bottomexpanding,left):
  """generate possible minimum and maximum points for a line on the first stratum, given the previous line, whether the convex stratum  polyomino is expanding or contracting, and how many cells are left."""
  maxx1=x2-1  #start the line, at most, where the line to the left ended
  minx2=x1+1 #end the line, at shortest, with the end of the first cell of the line inward
  maxx2=x2+left #end the line, at most, once all cells have been placed
  minx1=x1 #start the line, at least, where the line to the left begun, since this is directed. 
  if (not topexpanding):#if the sequence of the stratum's top columns has begun decreasing
    maxx2=min(maxx2, x2) #do not let it begin increasing again. 
  return(minx1, maxx1, minx2, maxx2)
def findminandpoints(x1,x2, topexpanding, bottomexpanding, lastnext, topnext, botnext ,left,end):
  """generate possible minimum and maximum points for a line in a stratum other than the first, which is in progress,  given the previous line, the line inwards of the current line, and whether the convex stratum polyomino and the $x,z$ polyomino are expanding or contracting along top and bottom, and how many cells are left"""
  maxx2=x2+left#the line must end by the point all cells are placed after the end of the previous line.
  inx1, inx2,oldy,oldz=lastnext#understand the record of the line in this y-value in the last stratum. 
  minx1=min(x1,inx1)#line can start at the first cell of either the line below or inwards. 
  if(not bottomexpanding):#if the current stratum's bottom is not nonincreasing
    minx1=max(minx1, x1) #start after the last row started
  if not botnext:#if the x-z polyomino's bottom is not nonincreasing
    minx1=max(minx1,inx1) #start after the inward row started. 
  maxx1=min(x2-1, inx2-1) #the line cannot start after the minimum of the start of the last cell of the previous line and the start of the last cell of the line inwards. 
  if(not topexpanding): #if current stratums top is not nondecreasing
    maxx2=min(maxx2, x2) #end before the last row ended
  if not topnext:#if current y-z polyomino's top is not nondecreasing
    maxx2=min(maxx2,inx2) #end before the inward row ended 
  minx2=max(x1+1, inx1+1) #the line cannot end before the maximum of the end of the first cell of the previous row and the end of the last cell of the inward row.
  return(minx1, maxx1, minx2, maxx2)
def declarenext(nextx1, nextx2, x1,x2, topexpanding, bottomexpanding,left,y,z,startlist,end, ymax, forwardlist,toplist, bottomlist ):
  """Given a declared new line, find if the top and bottom lines of the current plane's convex polyomino are still moving outwards."""
  topexpanding=topexpanding and nextx2>=x2 #check if top has decreased
  bottomexpanding=bottomexpanding and nextx1<=x1 #check if bottom has increased
  if(z>0):
    if(len(toplist)>y):#if there is already a record for this x,z polyomino. 
      if(len(forwardlist[z-1])>y+1-startlist[z-1]):
        inx1, inx2, oldy,oldz=forwardlist[z-1][y+1-startlist[z-1]]#check line inwards

        toplist[y+1]=toplist[y+1] and nextx2>=inx2 #check if top has decreased
        bottomlist[y+1]=bottomlist[y+1] and nextx1<=inx1 #check if bottom has increased
    else:#if this is the first line in this x,z polyomino, both lines of top and bottom move away from eachother. 
      toplist.append(True) 
      bottomlist.append(True)
  return countdirectedconvexpolycubes(nextx1, nextx2,topexpanding, bottomexpanding, left,y+1,z,startlist.copy(),end, ymax, copy.deepcopy(forwardlist),toplist.copy(), bottomlist.copy() )
def countdirectedconvexpolycubes(x1,x2,topexpanding, bottomexpanding, left,y,z,startlist,end, ymax, forwardlist,toplist, bottomlist):
  """recursively declare new lines, given the last line, whether the top and bottom lines of the current convex polyomino are expanding, the current position, the list of where, horizontally, each plane started, the greatest and least values of the maximum y, the polyomino so far, and the list of whether each polyomino of identical columns is expanding or contracting."""
  left=left-x2+x1 #count the cells placed in the current line. 
  if(z!=0 or y!=0):
    forwardlist[z].append((x1,x2,y,z))
  if(left<0):#if a negative number of cells somehow remain to be placed.
    raise Exception
  if(left==0):#if we have placed all our cells.  
    if(convexcheck(forwardlist)): #if it is convex
      opt=opts(formatone(forwardlist)) #find if staircase and if thick staircase. 
      return (1,opt[0]==True,opt[1]==True) #in order, convex, staircase, and thick staircase. 
    else:#if nonconvex
      return (0,0,0) 
  while(len(toplist)<y+2):#if this is the first line in this x,z polyomino, both lines of top and bottom move away from eachother. 
    toplist.append(True)
    bottomlist.append(True)
  topnext=toplist[y+1] #whether the next line's top can still increase, based on the line inward from it
  botnext=bottomlist[y+1] #whether the next line's bottom can still decrease, based on the line inward from it. 
  if(z>0 and len(forwardlist[z-1])>y+1-startlist[z-1]):
    lastnext=forwardlist[z-1][y+1-startlist[z-1]]#the line inward from the next line. 
    minx1, maxx1, minx2, maxx2=findminandpoints(x1,x2, topexpanding, bottomexpanding, lastnext, topnext, botnext, left, end) #find where next line can begin and end
  else:
    minx1, maxx1, minx2, maxx2=findminandpointsz0(x1,x2, topexpanding, bottomexpanding,left) #find where next line can begin and end
  countc=0
  counts=0
  countt=0
  before=len(forwardlist[0])
  if(z==0 or y+1<ymax):  #if a further row  in the polycube has been moved to and then abandoned in prior strata
   for nextx1 in range(minx1, maxx1+1):#for each canddiate start of the next line
      for nextx2 in range(max(minx2,nextx1+1), min(maxx2,nextx1+left)+1): #for each canddiate end of the next line
        theircountc,theircounts, theircountt=declarenext(nextx1, nextx2, x1,x2, topexpanding, bottomexpanding, left,y,z,copy.deepcopy(startlist),end, ymax, copy.deepcopy(forwardlist),copy.deepcopy(toplist), copy.deepcopy(bottomlist)) #recurse on the next line as defined by that start and end. 
        countc=countc+theircountc #add the count of convex polycubes to the running total.
        counts=counts+theircounts #add the count of staircase polycubes to the running total.
        countt=countt+theircountt #add the count of thick staircase polycubes to the running total.
  after=len(forwardlist[0])
  for nextlevelstart in range (startlist[z],y+1): #for each row in the current polycube,
    if(y<end):#if the furthest row in the polycube has been moved to and abandoned
      ymax=y #record the current row as a marker not to go beyond. 
    theircountc,theircounts, theircountt=newstart(left,nextlevelstart,z+1,copy.deepcopy(startlist),end,ymax, copy.deepcopy(forwardlist),copy.deepcopy(toplist), copy.deepcopy(bottomlist)) #for each row of this strata, recurse on rows starting immediately outward of this stratum. 
    countc=countc+theircountc
    counts=counts+theircounts
    countt=countt+theircountt
  if(left>7): #print a good deal if there are more than seven left, in part to make it clear the program is still running. 
    print("forwardlist")
    print(forwardlist)
    print("left")
    print(left)
    print("countc")
    print(countc)
    print("counts")
    print(counts)
    print("countt")
    print(countt)
    print("time")
    print(time.time()-init)

  return (countc, counts, countt)

def countconvexstartwrite(num): #iterate through possible first columns of the polycube, given the size of the polycube. 
    forwardlist=[[]]
    nextx1=0
    countc=0
    counts=0
    countt=0
    for i in range(1,num+1):
        nextx2=i
        theircountc, theircounts, theircountt=countdirectedconvexpolycubes(nextx1, nextx2, True, False, num,0,0,[0],0, num, [[(0,nextx2,0,0)]],[True], [False] )
        countc=countc+theircountc
        counts=counts+theircounts
        countt=countt+theircountt

        print("forwardlist") #the current  list of rows. 
        print([[(0,nextx2,0,0)]])
        print("countc") #the current number of convex polycubes so far counted.
        print(countc)
        print("counts") #the current number of staircase polycubes so far counted.
        print(counts)
        print("countt") #the current number of thick staircase polycubes so far counted. 
        print(countt)
        print("time")
        print(time.time()-init)
    return (countc, counts, countt)
def opts(poly):# check whether a polyomino is a staircase, and whether it is a thick staircase.

  #print(poly)

  max=poly[-1]
  staircase=True
  a=[]
  for pt in poly:
     if(pt[0]+pt[1]+pt[2]==len(a)): 
        a.append(1)
     else:
      a[pt[0]+pt[1]+pt[2]]+=1 #Count the number with each sum of coordinates.
     if pt[0]>max[0] or pt[1]>max[1] or pt[2]>max[2]:#if any cell is greater along any dimension then the last, it isn't a convex polycube.
        staircase=False

  #print(a)
  thickstaircase=(staircase and a[1:-1].count(1)==0)
  return staircase, thickstaircase

###############
#main:
for v in range(1,17): #iterate through polycube sizes. 
        init=time.time()
        a=countconvexstartwrite(v)

        print("time: "+str(time.time()-init))


          #if(t): print(poly)
        print("time: "+str(time.time()-init))
        print("v: "+str(v))
        print("convexpolys: "+str(a[0]))
        print("staircase: "+str(a[1]))
        print("thickstaircase: "+str(a[2]))
#print(countconvexstartwrite(13)[0])
