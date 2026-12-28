"""Where one Newton iteration of tools/nlblade_march.py spends its time."""
import os, sys, time; sys.path.insert(0,'tools')
import numpy as np
import l5tw_t133_split as T133, l5_oneway_bd_parity as bp, l5tw_t5d_cross as X5
from petsc4py import PETSc
mesh,asm,info=T133.solid_system(T133.RUN['n20'],print)
_,free,f=X5.rotating_system(asm,mesh,bp); free=np.asarray(free); n=asm.dofs_count
def tic(name,fn):
    t=time.time(); r=fn(); print(f'PROFILE {name} {time.time()-t:.2f} s',flush=True); return r
u=np.zeros(n)
tic('fint',lambda:asm._rust.assemble_fint(u,True)); r,c,v=tic('kt',lambda:asm._rust.assemble_kt(u))
K=tic('coo_to_petsc',lambda:asm._coo_to_petsc(np.asarray(r,np.int64),np.asarray(c,np.int64),np.asarray(v,float)))
iset=PETSc.IS().createGeneral(free.astype(PETSc.IntType)); A=tic('submatrix',lambda:K.createSubMatrix(iset,iset)); print('PROFILE nnz',A.getInfo()['nz_used'],'coo',len(v))
b=A.createVecLeft(); b.setArray(f[free]); x=b.duplicate()
def lu(ordering):
    opts=PETSc.Options(); opts['prof_mat_mumps_icntl_7']=ordering
    k=PETSc.KSP().create(); k.setOptionsPrefix('prof_'); k.setOperators(A); k.setType('preonly'); p=k.getPC(); p.setType('lu'); p.setFactorSolverType('mumps'); k.setFromOptions(); k.setUp(); k.solve(b,x)
    F=p.getFactorMatrix(); print('PROFILE ordering',ordering,'used',F.getMumpsInfog(7),'factor entries',F.getMumpsInfog(29)); return k
for o in (7,5,3,0): 
    try: tic(f'LU ordering {o}',lambda:lu(o))
    except Exception as e: print('PROFILE ordering',o,'failed',str(e)[:80])
