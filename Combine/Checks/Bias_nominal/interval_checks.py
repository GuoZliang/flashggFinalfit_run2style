"""Quality checks from the completed interval pilot."""
import math
import ROOT

def read_family(job,state):
    files=list(job.glob(f"higgsCombine_state{state}.MultiDimFit.*.root"))
    if len(files)!=1:return None,{}
    f=ROOT.TFile.Open(str(files[0]))
    result=None
    grid={}
    for row in f.Get("limit"):
        if int(row.pdfindex_ggH_13TeV)!=state:
            raise ValueError(f"{job.name}: wrong index at state {state}")
        r=float(row.r)
        if abs(row.quantileExpected+1)<.0001:
            result=(float(row.nll+row.nll0),r,float(row.nll0))
        elif math.isfinite(row.deltaNLL) and -0.03<=row.deltaNLL<100:
            grid[r]=float(row.deltaNLL)
    f.Close()
    return result,grid

def merge_family(a,b):
    first,x=a
    second,y=b
    if first is None:return b
    if second is None:return a
    if abs(first[2]-second[2])>1.e-5:
        raise ValueError("Retry NLL references differ")
    pivot=min((first,second),key=lambda val:val[0])
    values={}
    for source,points in ((first,x),(second,y)):
        for r,val in points.items():
            absolute=source[0]+val
            values[r]=min(values.get(r,math.inf),absolute)
    return pivot,{r:val-pivot[0] for r,val in values.items()}

def endpoints(best,grid):
    def cross(points):
        prev=best,0.
        found=None
        for r,nll in points:
            if abs(r-prev[0])>.251:return math.nan
            if found is not None:
                return found if nll>=threshold else math.nan
            if nll>=threshold:
                found=prev[0]+(r-prev[0])*(threshold-prev[1])/(nll-prev[1])
            prev=r,nll
        return math.nan
    threshold=.494473240739
    points=sorted(grid.items())
    return cross((a,b) for a,b in reversed(points) if a<best),cross((a,b) for a,b in points if a>best)

EMPTY=(math.nan,math.nan,math.nan,-1)
INDEX="pdfindex_ggH_13TeV"
THRESHOLD=.494473240739

def valid(point):
    r,lo,hi,_=point
    return -19.9996<lo<r<hi<19.9996

def pull(point):
    r,lo,hi,_=point
    return (r-1)/(.5*(hi-lo)) if valid(point) else math.nan

def read_singles(path):
    f=ROOT.TFile.Open(str(path))
    result={}
    for row in f.Get("limit"):
        point=result.setdefault(int(row.iToy),list(EMPTY))
        q=float(row.quantileExpected)
        if abs(q+1)<.0001:
            point[0]=float(row.r)
            point[3]=int(getattr(row,INDEX))
        elif abs(q+.32)<.005:
            point[1]=float(row.r)
        elif abs(q-.32)<.005:
            point[2]=float(row.r)
    f.Close()
    return result

def floating_grid(job,baseline):
    f=ROOT.TFile.Open(str(next(job.glob("higgsCombine_grid.MultiDimFit.*.root"))))
    best=math.nan
    index=-1
    points=[]
    for row in f.Get("limit"):
        if abs(row.quantileExpected+1)<.0001:
            best=float(row.r)
            index=int(getattr(row,INDEX))
        elif math.isfinite(row.deltaNLL) and row.deltaNLL<100:
            points.append((float(row.r),float(row.deltaNLL)))
    f.Close()
    if not math.isfinite(best) or abs(best-baseline[0])>.05 or index!=baseline[3] or any(y<-.03 for _,y in points):
        return EMPTY
    points.sort()
    def bracket(items,spacing):
        prev=best,0.
        outside=None
        for r,nll in items:
            if abs(r-prev[0])>2*spacing+1e-6:return math.nan
            if outside is not None:
                return outside if nll>=THRESHOLD else math.nan
            if nll>=THRESHOLD:
                outside=prev[0]+(r-prev[0])*(THRESHOLD-prev[1])/(nll-prev[1])
            prev=r,nll
        return math.nan
    def bounds(items,step):
        return (bracket(((r,y) for r,y in reversed(items) if r<best),step),
                bracket(((r,y) for r,y in items if r>best),step))
    lo,hi=bounds(points,.0625)
    c_lo,c_hi=bounds([(r,y) for r,y in points if round((r+20)*16)%2==0],.125)
    if not all(map(math.isfinite,(lo,hi,c_lo,c_hi))) or max(abs(lo-c_lo),abs(hi-c_hi))>.06:
        return EMPTY
    return best,lo,hi,index

def envelope(fitted):
    good={i:pair[0] for i,pair in enumerate(fitted) if pair[0] is not None}
    if not fitted or len(good)!=len(fitted):
        return EMPTY
    if max(a[2] for a in good.values())-min(a[2] for a in good.values())>1e-5:
        return EMPTY
    index=min(good,key=lambda i:good[i][0])
    value,best,_=good[index]
    grid={}
    for x in set.union(*(set(scan) for _,scan in fitted)):
        observed={i:good[i][0]+fitted[i][1][x] for i in good if x in fitted[i][1]}
        point=min(observed.values())
        if all(point<=good[i][0]-.03 for i in good.keys()-observed.keys()):
            grid[x]=point-value
    if any(y<-.03 for y in grid.values()):
        return EMPTY
    lo,hi=endpoints(best,grid)
    return best,lo,hi,index
