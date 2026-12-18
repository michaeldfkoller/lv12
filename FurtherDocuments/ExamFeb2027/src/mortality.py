"""Standard mortality of the exam fruef_ws_27, identical to the appendix "Mortality to be used".

gender: 0 = man, 1 = woman;  x: age;  t: calendar year.
Task 2: valuation date t0 = 2026 (generational).  Task 3: t = 2020 for all ages.
Usage:  from mortality import Qx
"""
import numpy as np


def Qx(gender,x,t,param =[]): #Mortality incl trend
# Note gender == 0: man ; otherwise woman
    # This is our default mortality
    if gender == 0:
        a =[2.34544649e+01,8.70547812e-02,7.50884047e-05,-1.67917935e-02]
    else:
        a =[2.66163571e+01,8.60317509e-02,2.56738012e-04,-1.91632675e-02]
    return(min(1,max(0,np.exp(a[0]+(a[1]+a[2]*x)*x+a[3]*t))))

def QxNoTrend(gender,x,t,param =[]): #Mortality no trend
    return(Qx(gender,x,2024,param =param))
