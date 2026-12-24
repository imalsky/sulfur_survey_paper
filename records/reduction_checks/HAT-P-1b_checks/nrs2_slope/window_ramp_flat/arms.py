"""HAT-P-1b NRS2: one Stage 1 run (our settings), the ramps fitted several times on different groups; rates saved per arm.
usage: HP1_TOP=<tree> arms.py"""
import os,sys,runpy
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/frozen/dae2318f/code/reduction_pipeline")
import reduce as R
from eureka.S1_detector_processing import ramp_fitting
from jwst.gain_scale.gain_scale_step import GainScaleStep
ARMS={"all":(None,None),"early":(0,8),"late":(10,18),"first13":(0,12),"first16":(0,15),"nofirst":(1,18),"nolast":(0,17)}
fit=ramp_fitting.Eureka_RampFitStep.process; seg=[0]
def process(self,model):
    parts={a:model.copy() for a in ARMS}; result=fit(self,model); seg[0]+=1
    for a,m in parts.items():
        self.firstgroup,self.lastgroup=ARMS[a]; r=GainScaleStep.call(fit(self,m)[1]); d=f"{os.environ['HP1_TOP']}/arms/{a}"; os.makedirs(d,exist_ok=True)
        r.save(f"{d}/seg{seg[0]:03d}_{os.getpid()}_calints.fits"); r.close(); m.close()
    self.firstgroup=self.lastgroup=None; return result
ramp_fitting.Eureka_RampFitStep.process=process
sys.argv=["hp1_r6.py","s1"]; runpy.run_path(H+"/hp1_r6.py",run_name="__main__")
