###############################################C&CG algorihtm###############################################

from gurobipy import *
import matplotlib.pyplot as plt
import numpy as np
import xlrd
import time
from collections import OrderedDict 

def ReadData(DataPath, Requests, Traveltime):
    print("ReadData !")
    data = xlrd.open_workbook(DataPath)
    table = data.sheets()[0]       
    nrows = table.nrows            
    count = 1
    
    for i in range(1, nrows):
        row = table.row_values(i)
        if row[0] not in Requests.keys():  
            Requests[row[0]] = [count, row[1], row[2], row[3], row[4], row[5]]
            count = count+1 
           
    table = data.sheets()[1]
    nrows = table.nrows
    count = 1
    for i in range(1, nrows):
        row = table.row_values(i)
        if row[0] not in Traveltime.keys(): 
            Traveltime[row[0]] = [count, row[1], row[2],row[3], row[4],row[5], row[6],row[7],row[8],row[9],\
                                      row[10], row[11],row[12], row[13], row[14], row[15], row[16], row[17], row[18], row[19],\
                                          row[20]]  
            count = count+1 


try:
    start_time = time.time()
    
    DataPath = 'ins_8.xls'
    Requests = OrderedDict()
    Traveltime = OrderedDict()
    ReadData(DataPath, Requests, Traveltime)

    N=8
    Tmax=120
    s=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
    ss = sum(s)
    
    c1=8
    Cwat = 8
    cpre=6
    cdel=10
    c3=100
    
    UN=5
    M=200
    
    LB = -np.inf
    UB = np.inf
    iter_cnt = 0
    eps = 0.001
    Gap = np.inf
    
    V=[]
    Vp=[]
    Vd=[]
    Vpd=[]
    
    pub=[UB];plb=[LB];piter=[0]
    
    xindex={}
    vindex={}
    yindex={}
    yfindex={}
    Eyindex={}
    Lyindex={}
    
    pindex={}
    Lpindex={}
    Laindex={}
    dpindex={}
    Nindex={}
    tt = {}
    windex = {}
    Vpindex = {}
    Vdindex = {}
    
    for i in range(2*N+2):
        V.append(i)
        if i!=0 and i!=2*N+1:
            Vpd.append(i)
            
    for i in range(1,N+1):
        Vp.append(i)
        Vpindex[i] = Cwat
    for i in range(N+1,2*N+1):
        Vd.append(i)
    
    tindex = {}
    for i in V:
        tindex[i] = 0
    
    for tr in Traveltime.keys():
        i = int(Traveltime[tr][1])
        j = int(Traveltime[tr][2])
        xindex[i, j] = 0
                
    for i in xindex.keys():
        if i[1] in Vp:
            windex[i] = 0
            
    for i in Vpd:
        vindex[i]=0  

    for i in Vpd:
        for j in Requests.keys():
            if i==Requests[j][0]:
                yindex[i]=(-c3)*Requests[j][5]
                yfindex[i]=c3*Requests[j][5]
                Lyindex[i]=cdel*Requests[j][4]
                if i in Vd:
                    Vdindex[i] = cpre*Requests[j][4]
                break
                   
    for i in xindex.keys():
        for tr in Traveltime.keys():
            if i[0] == Traveltime[tr][1] and i[1] == Traveltime[tr][2]:
                TN = int(Traveltime[tr][4]) 
                Nindex[i]=TN
                tt[i] = Traveltime[tr][3]    
                for n in range(1,TN+1):  
                   pindex[i[0],i[1],n]=(Traveltime[tr][12+n])*c1 
                   Lpindex[i[0],i[1],n]=Traveltime[tr][12+n]   
                   dpindex[i[0],i[1],n]=Traveltime[tr][4+n]   
                   if n <= TN-1:
                           Laindex[i[0],i[1],n]=0
                break  
    
    #master problem
    Mmodel=Model()
    #add decision variables
    ff = Mmodel.addVar(vtype=GRB.CONTINUOUS, lb=0, ub=4000, name='ff')
    p = Mmodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='p') 
    Ey = Mmodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Ey')   
    Ly = Mmodel.addVars(Lyindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Ly')   
    y = Mmodel.addVars(yindex.keys(), vtype=GRB.BINARY, name='y')   
    Wt = Mmodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Wt') 
    
    x = Mmodel.addVars(xindex.keys(), vtype=GRB.BINARY, name='x')  
    ET = Mmodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET') 
    LT = Mmodel.addVars(vindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LT')
    w = Mmodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w') 
    WT = Mmodel.addVars(windex.keys(), lb=0, ub=200, vtype=GRB.CONTINUOUS, name='WT') 
     
    ta = Mmodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta')
    td = Mmodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td')
    
    ln = Mmodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln')
    Lta = Mmodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta')
    
    u1 = Mmodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1')
    u2 = Mmodel.addVars(vindex.keys(), vtype=GRB.BINARY, name='u2')
    u3 = Mmodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3')
    
    #set objective
    Mmodel.setObjective(ff, GRB.MINIMIZE)
    #add constraints
    expr = LinExpr()
    for i in pindex.keys():
        expr.addTerms(pindex[i], p[i])
    for i in Vpindex.keys():
        expr.addTerms(Vpindex[i], Wt[i])
    for i in Vdindex.keys():
        expr.addTerms(Vdindex[i], Ey[i])
    for i in yindex.keys():
        expr.addTerms(Lyindex[i], Ly[i])
        expr.addTerms(yindex[i], y[i])
        expr.addConstant(yfindex[i])
    Mmodel.addConstr(ff >= expr)
        
    #linearization constraints
    for tp in pindex.keys():
        Mmodel.addConstr(p[tp] <= ln[tp])
        Mmodel.addConstr(p[tp] >= ln[tp]-(1-x[tp[0],tp[1]]))
        Mmodel.addConstr(p[tp] <= x[tp[0],tp[1]])
        
    #linearization constraints
    for i in Vpd:  
        for j in Requests.keys():
            if i==Requests[j][0]:
                Mmodel.addConstr(ta[i]-Requests[j][3] <= LT[i])
                Mmodel.addConstr(LT[i] <= ta[i]-Requests[j][3]+u2[i]*M)
                Mmodel.addConstr(LT[i] <= (1-u2[i])*M)
                if i in Vd:
                    Mmodel.addConstr(Requests[j][2]-ta[i] <= ET[i])
                    Mmodel.addConstr(ET[i] <= Requests[j][2]-ta[i]+u1[i]*M)
                    Mmodel.addConstr(ET[i] <= (1-u1[i])*M)
                break
    
    for i in Vdindex.keys():
        Mmodel.addConstr(Ey[i] <= ET[i])
        Mmodel.addConstr(Ey[i] >= ET[i]-M*(1-y[i]))   
        Mmodel.addConstr(Ey[i] <= M*y[i])
              
    for i in yindex.keys():
        Mmodel.addConstr(Ly[i] <= LT[i])
        Mmodel.addConstr(Ly[i] >= LT[i]-M*(1-y[i]))    
        Mmodel.addConstr(Ly[i] <= M*y[i])
    
    for i in Vpindex.keys():
        Mmodel.addConstr(Wt[i] <= w[i])
        Mmodel.addConstr(Wt[i] >= w[i]-M*(1-y[i]))     
        Mmodel.addConstr(Wt[i] <= M*y[i])   
        
    #flow fonservation constraints
    Mmodel.addConstr(x.sum(0,'*') == 1)
    Mmodel.addConstr(x.sum('*',2*N+1) == 1)
    
    for j in Vpd:
        Mmodel.addConstr(x.sum('*',j)-x.sum(j,'*') == 0)
        Mmodel.addConstr(x.sum('*',j) == y[j])
    for i in Vp:
        Mmodel.addConstr(y[i] == y[i+N])
                 
    #service time constraints
    for i in Vp:
        for j in Vd:
            Mmodel.addConstr(ta[i] <= ta[j])
    
    Mmodel.addConstr(ta[0] == 0)
    for i in V:
        Mmodel.addConstr(td[i] == ta[i]+s[i])                           
  
    #waiting time constraints
    for i in windex.keys():
        Mmodel.addConstr(w[i[1]] <= WT[i]+M*(1-x[i]))
        Mmodel.addConstr(w[i[1]] >= WT[i]-M*(1-x[i]))
    #arrival time constraints    
    for i in xindex.keys():
        expr = LinExpr() 
        for j in Lpindex.keys():
            if i[0] == j[0] and i[1] == j[1]:
                expr.addTerms(Lpindex[j], ln[j])
        if i[1] in Vp:
            Mmodel.addConstr(td[i[0]]+expr+w[i[1]] <= ta[i[1]]+M*(1-x[i]))  
            for k in Requests.keys():
                if i[1] == Requests[k][0]:
                     Mmodel.addConstr(Requests[k][2]-(td[i[0]]+expr) <= WT[i])
                     Mmodel.addConstr(WT[i] <= Requests[k][2]-(td[i[0]]+expr)+u3[i]*M)
                     Mmodel.addConstr(WT[i] <= (1-u3[i])*M)
        else:
            Mmodel.addConstr(td[i[0]]+expr<= ta[i[1]]+M*(1-x[i]))   
        
    #maximum operating time constraints
    LLpindex_tupledict = {}
    LLpindex_tupledict = tupledict(Lpindex)
    expr = LinExpr()
    for i in yindex.keys():
        expr.addTerms(s[i], y[i])
    Mmodel.addConstr(td[0]+p.prod(LLpindex_tupledict)+expr+Wt.sum('*') == ta[2*N+1]) 
    Mmodel.addConstr(ta[2*N+1] <= Tmax)
   
    #linearization constraints for travel times
    for i in xindex.keys():   
        Mmodel.addConstr(ln.sum(i[0], i[1], '*') == 1)
        Mmodel.addConstr(Lta.sum(i[0], i[1], '*') == 1)
        expr=LinExpr()
        for tr in dpindex.keys():
            if i[0]==tr[0] and i[1] == tr[1]:
                    expr.addTerms(dpindex[tr], ln[tr])
        Mmodel.addConstr(expr==td[i[0]])
    
    for i in xindex.keys():
        for tr in Nindex.keys():
            if i==tr:
                TN = int(Nindex[tr])  
                for n in range(1,TN+1):
                    if n==1:
                        Mmodel.addConstr(ln[i[0],i[1],n]<=Lta[i[0],i[1],n])
                    elif n>=2 and n<=TN-1:
                        Mmodel.addConstr(ln[i[0],i[1],n]<=Lta[i[0],i[1],n]+Lta[i[0],i[1],n-1])
                    else:
                        Mmodel.addConstr(ln[i[0],i[1],n]<=Lta[i[0],i[1],n-1]) 
                break
      
    
   
    DualReductions = 0
    start_time = time.time()
    Mmodel.optimize() 
    Mmodel.write("Mmodel.lp")       
   
    if Mmodel.status == GRB.INFEASIBLE:
        print('Optimization was stopped with status %d' % Mmodel.status)
        # do IIS, find infeasible constraints
        Mmodel.computeIIS()
        for c in Mmodel.getConstrs():
            if c.IISConstr:
                print('%s' % c.constrName)
                
    elif Mmodel.status == GRB.OPTIMAL:
       print('-'*20,'Solved Successfully','-'*20)
       print(f'Solve Time: {time.time()-start_time} s')
       print('obj: %g' % Mmodel.ObjVal)
    
    #update LB
    LB = max(LB, Mmodel.ObjVal)
    print('LB: {}'.format(LB))
    
    x_sol = {}
    for i in xindex.keys():
        x_sol[i] = x[i].X    
    
    y_sol = {}
    for j in yindex.keys():
        y_sol[j] = y[j].X
    
    #Subproblem
    Smodel = Model()
    
    sta = Smodel.addVars(xindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='sta') 
    ET_m = Smodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET_m')  
    LT_m = Smodel.addVars(yindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LT_m')  
    
    w_m = Smodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w_m') 
    WT_m = Smodel.addVars(windex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='WT_m') 
    ln_m = Smodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln_m')
    Lta_m = Smodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta_m')
    
    ta_m = Smodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta_m')  
    td_m = Smodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td_m')  
    u1_m = Smodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1_m')
    u2_m = Smodel.addVars(vindex.keys(), vtype=GRB.BINARY, name='u2_m')
    u3_m = Smodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3_m')
    
    #set objective
    expr = LinExpr()
    for i in xindex.keys():
         expr.addTerms(c1*tt[i]*x_sol[i], sta[i])    
    for i in pindex.keys():
        expr.addTerms(pindex[i]*x_sol[i[0],i[1]], ln_m[i])
    for i in Vpindex.keys():
        expr.addTerms(Vpindex[i]*y_sol[i], w_m[i])
    for i in Vdindex.keys():
        expr.addTerms(Vdindex[i]*y_sol[i], ET_m[i])
    for i in yindex.keys():
        expr.addTerms(Lyindex[i]*y_sol[i], LT_m[i])
        expr.addConstant(yfindex[i]*(1-y_sol[i]))
    
    Smodel.setObjective(expr,GRB.MAXIMIZE)     

    #constraints
    Smodel.addConstr(sta.sum('*','*') <= UN)
    
    #linearization constraints for max
    for i in Vpd:
        for j in Requests.keys():
            if i == Requests[j][0]:
                Smodel.addConstr(ta_m[i]-Requests[j][3] <= LT_m[i])
                Smodel.addConstr(LT_m[i] <= ta_m[i]-Requests[j][3]+u2_m[i]*M)
                Smodel.addConstr(LT_m[i] <= (1-u2_m[i])*M)
                if i in Vd:
                    Smodel.addConstr(Requests[j][2]-ta_m[i] <= ET_m[i])
                    Smodel.addConstr(ET_m[i] <= Requests[j][2]-ta_m[i]+u1_m[i]*M)
                    Smodel.addConstr(ET_m[i] <= (1-u1_m[i])*M)
                break
    
    #service time constraints
    for i in Vp:
        for j in Vd:
            Smodel.addConstr(ta_m[i] <= ta_m[j])
    
    Smodel.addConstr(ta_m[0] == 0)
    for i in V:
        Smodel.addConstr(td_m[i] == ta_m[i]+s[i])                      
    
    #watting time constraints
    for i in windex.keys():
        Smodel.addConstr(w_m[i[1]] <= WT_m[i]+M*(1-x_sol[i]))
        Smodel.addConstr(w_m[i[1]] >= WT_m[i]-M*(1-x_sol[i]))
        
    #arrival time constraints  
    for i in xindex.keys():
        expr = LinExpr() 
        for j in Lpindex.keys():
            if i[0] == j[0] and i[1] == j[1]:
                expr.addTerms(Lpindex[j], ln_m[j])
        if i[1] in Vp:
            Smodel.addConstr(td_m[i[0]]+expr+sta[i]*tt[i]+w_m[i[1]] <= ta_m[i[1]]+M*(1-x_sol[i]))  
            for k in Requests.keys():
                if i[1] == Requests[k][0]:
                     Smodel.addConstr(Requests[k][2]-(td_m[i[0]]+expr+sta[i]*tt[i]) <= WT_m[i])
                     Smodel.addConstr(WT_m[i] <= Requests[k][2]-(td_m[i[0]]+expr+sta[i]*tt[i])+u3_m[i]*M)
                     Smodel.addConstr(WT_m[i] <= (1-u3_m[i])*M)
        else:
            Smodel.addConstr(td_m[i[0]]+expr+sta[i]*tt[i] <= ta_m[i[1]]+M*(1-x_sol[i]))   
        
    #maximum operating time constraints
    exprc = LinExpr()
    for i in Lpindex.keys():
        exprc.addTerms(Lpindex[i]*x_sol[i[0],i[1]], ln_m[i])    
    for i in xindex.keys():
        exprc.addTerms(tt[i]*x_sol[i], sta[i])
    for i in Vpindex.keys():
        exprc.addTerms(y_sol[i], w_m[i])
    for i in yindex.keys():
        exprc.addConstant(s[i]*y_sol[i])
    Smodel.addConstr(exprc+td_m[0] == ta_m[2*N+1])    
    Smodel.addConstr(ta_m[2*N+1] <= Tmax)


    #linearization constraints for travel times
    for i in xindex.keys():   
        Smodel.addConstr(ln_m.sum(i[0], i[1], '*') == 1)
        Smodel.addConstr(Lta_m.sum(i[0], i[1], '*') == 1)
        expr = LinExpr()
        for tr in dpindex.keys():
            if i[0] == tr[0] and i[1] == tr[1]:
                    expr.addTerms(dpindex[tr], ln_m[tr])
        Smodel.addConstr(expr == td_m[i[0]])
    
    for i in xindex.keys():
        for tr in Nindex.keys():
            if i==tr:
                TN = int(Nindex[tr])  
                for n in range(1,TN+1):
                    if n==1:
                        Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n])
                    elif n>=2 and n<=TN-1:
                        Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n]+Lta_m[i[0],i[1],n-1])
                    else:
                        Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n-1])
                break
   
    Smodel.optimize() 
    Smodel.write("Smodel.lp") 
    
    if Smodel.status == GRB.INFEASIBLE:
        print('Optimization was stopped with status %d' % Smodel.status)
        # do IIS, find infeasible constraints
        Smodel.computeIIS()
        for c in Smodel.getConstrs():
           if c.IISConstr:
               print('%s' % c.constrName)
            
    elif Smodel.status == GRB.OPTIMAL:
        print('-'*20,'Solved Successfully','-'*20)
        print(f'Solve Time: {time.time()-start_time} s')
       
        if Smodel.status == GRB.OPTIMAL:
            if Smodel.ObjVal < UB:  
               UB = Smodel.ObjVal
               x_opt = {}
               y_opt = {}
               sta_opt = {}
               for i in xindex.keys():
                   if x_sol[i] == 1:
                       x_opt[i] = x_sol[i]
                   if sta[i].X > 0:
                       sta_opt[i]= sta[i].X
                   
               for i in yindex.keys():
                   if y_sol[i] == 1:
                       y_opt[i] = y_sol[i]
               ta_sol = {}
               td_sol = {}
               w_sol = {}
               ET_sol = {}
               LT_sol = {}
               sta_sol = {}
               
               for i in tindex.keys():
                   ta_sol[i] = ta_m[i].X
                   td_sol[i] = td_m[i].X
               for i in yindex.keys():
                   LT_sol[i] = LT_m[i].X
               for i in Vpindex.keys():
                   w_sol[i] = w_m[i].X
               for i in Vdindex.keys():
                   ET_sol[i] = ET_m[i].X
               for i in xindex.keys():
                   sta_sol[i] = sta[i].X
 
    plb.append(LB)
    pub.append(UB)
    piter.append(iter_cnt)
    Gap = round(100 * (UB - LB) / UB, 2)
    print('Gap: {} %  '.format(Gap), end='\t')
    
    p_k = {}
    ln_k = {}
    Lta_k = {}
    Wt_k = {}
    Ey_k = {}
    Ly_k = {}
    w_k = {}
    ET_k = {}
    LT_k = {}
    ta_k = {}
    td_k = {}
    WT_k = {}
    u1_k = {}
    u2_k = {}
    u3_k = {}           
    ############################start iteration##########################################
    while (UB-LB > eps):
        iter_cnt = iter_cnt + 1
        print('\n iter : {} '.format(iter_cnt), end='\t | ')

        if Smodel.status == GRB.INFEASIBLE:
            print('Optimization was stopped with status %d' % Smodel.status)
            # do IIS, find infeasible constraints
            Smodel.computeIIS()
            for c in Smodel.getConstrs():
                if c.IISConstr:
                    print('%s' % c.constrName)
            break  

        if Smodel.status == GRB.OPTIMAL:
            sta_sol = {}
            for i in xindex.keys():
                sta_sol[i] = sta[i].X
                
            #add new constraints to the master problem
            for i in pindex.keys():
                p_k[i[0], i[1], i[2], iter_cnt] = Mmodel.addVar(lb=0, ub=1, vtype=GRB.CONTINUOUS, name='pk_%s_%s_%s_%s' % (i[0], i[1], i[2], iter_cnt))
                ln_k[i[0], i[1], i[2], iter_cnt] = Mmodel.addVar(lb=0, ub=1, vtype=GRB.CONTINUOUS, name='lnk_%s_%s_%s_%s' % (i[0], i[1], i[2], iter_cnt))
            for  i in Laindex.keys():
                Lta_k[i[0], i[1], i[2], iter_cnt] = Mmodel.addVar(vtype=GRB.BINARY, name='Ltak_%s_%s_%s_%s' % (i[0], i[1], i[2], iter_cnt))
            
            for i in tindex.keys():
                ta_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=150, vtype=GRB.CONTINUOUS, name='tak_%s_%s' % (i, iter_cnt))
                td_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=150, vtype=GRB.CONTINUOUS, name='tdk_%s_%s' % (i, iter_cnt))
            for i in Vpindex.keys():
                w_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='wk_%s_%s' % (i, iter_cnt))
                Wt_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Eyk_%s_%s' % (i, iter_cnt))
            for i in Vdindex.keys():
                ET_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ETk_%s_%s' % (i, iter_cnt))
                Ey_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Eyk_%s_%s' % (i, iter_cnt))
                u1_k[i, iter_cnt] = Mmodel.addVar(vtype=GRB.BINARY, name='u1k_%s_%s' % (i, iter_cnt))
            
            for i in vindex.keys():
                Ly_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='Lyk_%s_%s' % (i, iter_cnt))
                LT_k[i, iter_cnt] = Mmodel.addVar(lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LTk_%s_%s' % (i, iter_cnt))
                u2_k[i, iter_cnt] = Mmodel.addVar(vtype=GRB.BINARY, name='u2k_%s_%s' % (i, iter_cnt))
            for i in windex.keys():
                WT_k[i[0], i[1], iter_cnt] = Mmodel.addVar(lb=0, ub=200, vtype=GRB.CONTINUOUS, name='WTk_%s_%s_%s' % (i[0], i[1], iter_cnt))
                u3_k[i[0], i[1], iter_cnt] = Mmodel.addVar(vtype=GRB.BINARY, name='u3k_%s_%s_%s' % (i[0], i[1], iter_cnt))
                
            
            #add constraints
            expr = LinExpr()
            for i in pindex.keys():
                expr.addTerms(pindex[i], p_k[i[0], i[1], i[2], iter_cnt])
            for i in xindex.keys():
                expr.addTerms(c1*sta_sol[i]*tt[i], x[i])
            for i in Vpindex.keys():
                expr.addTerms(Vpindex[i], Wt_k[i, iter_cnt])
            for i in Vdindex.keys():
                expr.addTerms(Vdindex[i], Ey_k[i, iter_cnt])
            for i in yindex.keys():
                expr.addTerms(Lyindex[i], Ly_k[i, iter_cnt])
                expr.addTerms(yindex[i], y[i])
                expr.addConstant(yfindex[i])
            Mmodel.addConstr(ff >= expr)
            
            #linearization constraints
            for i in pindex.keys():
                Mmodel.addConstr(p_k[i[0], i[1], i[2], iter_cnt] <= ln_k[i[0], i[1], i[2], iter_cnt])
                Mmodel.addConstr(p_k[i[0], i[1], i[2], iter_cnt] >= ln_k[i[0], i[1], i[2], iter_cnt]-(1-x[i[0], i[1]]))
                Mmodel.addConstr(p_k[i[0], i[1], i[2], iter_cnt] <= x[i[0], i[1]])
           
            #linearization constraints
            for i in Vpd:  
                for j in Requests.keys():
                    if i == Requests[j][0]:
                        Mmodel.addConstr(ta_k[i, iter_cnt]-Requests[j][3] <= LT_k[i, iter_cnt])
                        Mmodel.addConstr(LT_k[i, iter_cnt] <= ta_k[i, iter_cnt]-Requests[j][3]+u2_k[i, iter_cnt]*M)
                        Mmodel.addConstr(LT_k[i, iter_cnt] <= (1-u2_k[i, iter_cnt])*M)
                        if i in Vd:
                            Mmodel.addConstr(Requests[j][2]-ta_k[i, iter_cnt] <= ET_k[i, iter_cnt])
                            Mmodel.addConstr(ET_k[i, iter_cnt] <= Requests[j][2]-ta_k[i, iter_cnt]+u1_k[i, iter_cnt]*M)
                            Mmodel.addConstr(ET_k[i, iter_cnt] <= (1-u1_k[i, iter_cnt])*M)
                        break
             
            for i in Vdindex.keys():
                Mmodel.addConstr(Ey_k[i, iter_cnt] <= ET_k[i, iter_cnt])
                Mmodel.addConstr(Ey_k[i, iter_cnt] >= ET_k[i, iter_cnt]-M*(1-y[i]))  
                Mmodel.addConstr(Ey_k[i, iter_cnt] <= M*y[i])  
                
            for i in yindex.keys():
                Mmodel.addConstr(Ly_k[i, iter_cnt] <= LT_k[i, iter_cnt])
                Mmodel.addConstr(Ly_k[i, iter_cnt] >= LT_k[i, iter_cnt]-M*(1-y[i]))  
                Mmodel.addConstr(Ly_k[i, iter_cnt] <= M*y[i])
           
            for i in Vpindex.keys():
                Mmodel.addConstr(Wt_k[i, iter_cnt] <= w_k[i, iter_cnt])
                Mmodel.addConstr(Wt_k[i, iter_cnt] >= w_k[i, iter_cnt]-M*(1-y[i]))     
                Mmodel.addConstr(Wt_k[i, iter_cnt] <= M*y[i])
            #service time constraints
            for i in Vp:
                for j in Vd:
                    Mmodel.addConstr(ta_k[i, iter_cnt] <= ta_k[j, iter_cnt])
            
            Mmodel.addConstr(ta_k[0, iter_cnt] == 0)
            for i in V:
                Mmodel.addConstr(td_k[i, iter_cnt] == ta_k[i, iter_cnt]+s[i])             
            
            #waiting time constraints
            for i in windex.keys():
                Mmodel.addConstr(w_k[i[1], iter_cnt] <= WT_k[i[0], i[1], iter_cnt]+M*(1-x[i]))
                Mmodel.addConstr(w_k[i[1], iter_cnt] >= WT_k[i[0], i[1], iter_cnt]-M*(1-x[i]))
                
            for i in xindex.keys():
                expr = LinExpr() 
                for j in Lpindex.keys():
                    if i[0] == j[0] and i[1] == j[1]:
                        expr.addTerms(Lpindex[j], ln_k[j[0], j[1], j[2], iter_cnt])
                if i[1] in Vp:
                    Mmodel.addConstr(td_k[i[0], iter_cnt]+expr+sta_sol[i]*tt[i]+w_k[i[1], iter_cnt] <= ta_k[i[1], iter_cnt]+M*(1-x[i]))    
                    for k in Requests.keys():
                        if i[1] == Requests[k][0]:
                             Mmodel.addConstr(Requests[k][2]-(td_k[i[0], iter_cnt]+expr+sta_sol[i]*tt[i]) <= WT_k[i[0], i[1], iter_cnt])
                             Mmodel.addConstr(WT_k[i[0], i[1], iter_cnt] <= Requests[k][2]-(td_k[i[0], iter_cnt]+expr+sta_sol[i]*tt[i])+u3_k[i[0], i[1], iter_cnt]*M)
                             Mmodel.addConstr(WT_k[i[0], i[1], iter_cnt] <= (1-u3_k[i[0], i[1], iter_cnt])*M)
                else:
                    Mmodel.addConstr(td_k[i[0], iter_cnt]+expr+sta_sol[i]*tt[i] <= ta_k[i[1], iter_cnt]+M*(1-x[i]))    
                
            #maximum operating time constraints
            exprc = LinExpr()
            for i in Lpindex.keys():
                exprc.addTerms(Lpindex[i], p_k[i[0], i[1], i[2], iter_cnt])       
            for i in xindex.keys():
                exprc.addTerms(tt[i]*sta_sol[i], x[i])
            for i in Vpindex.keys():
                exprc.addTerms(1, Wt_k[i, iter_cnt])
            for i in yindex.keys():
                exprc.addTerms(s[i], y[i])
            Mmodel.addConstr(exprc+td_k[0, iter_cnt] == ta_k[2*N+1, iter_cnt])    
            Mmodel.addConstr(ta_k[2*N+1, iter_cnt] <= Tmax)
                 
            
            #linearization constraints for travel times
            for i in xindex.keys():
                expra = LinExpr()
                exprb = LinExpr()
                exprc = LinExpr()
                for j in pindex.keys():
                    if i[0] == j[0] and i[1] == j[1]:
                        expra.addTerms(1, ln_k[j[0], j[1], j[2], iter_cnt])
                        exprb.addTerms(dpindex[j], ln_k[j[0], j[1], j[2], iter_cnt])
                Mmodel.addConstr(expra == 1)
                Mmodel.addConstr(exprb == td_k[i[0], iter_cnt])
                for r in Laindex.keys():
                    if i[0] == r[0] and i[1] == r[1]:
                        exprc.addTerms(1, Lta_k[r[0], r[1], r[2], iter_cnt])
                Mmodel.addConstr(exprc == 1)  
            
            for i in xindex.keys():
                for tr in Nindex.keys():
                    if i == tr:
                        TN = int(Nindex[tr])  
                        for n in range(1,TN+1):
                            if n == 1:
                                Mmodel.addConstr(ln_k[i[0], i[1], n, iter_cnt] <= Lta_k[i[0], i[1], n, iter_cnt])
                            elif n >= 2 and n <= TN-1:
                                Mmodel.addConstr(ln_k[i[0], i[1], n, iter_cnt] <= Lta_k[i[0], i[1], n, iter_cnt]+Lta_k[i[0], i[1], n-1, iter_cnt])
                            else:
                                Mmodel.addConstr(ln_k[i[0], i[1], n, iter_cnt] <= Lta_k[i[0], i[1], n-1, iter_cnt])  
                        break
            
            Mmodel.optimize()
            Mmodel.write("Mmodel.lp")
            if Mmodel.status == GRB.INFEASIBLE:
                print("\n***********MP is infeasible***********")
                print('Optimization was stopped with status %d' % Mmodel.status)
              # do IIS, find infeasible constraints
                Mmodel.computeIIS()
                for c in Mmodel.getConstrs():
                   if c.IISConstr:
                       print('%s' % c.constrName)
            elif Mmodel.status == GRB.OPTIMAL:
              # update LB
               LB = max(LB, Mmodel.ObjVal)
               print('\nObj(master): {}'.format(Mmodel.ObjVal), end='\t | ')
               print('LB (iter {}): {}'.format(iter_cnt, LB), end='\t | ')

              # update SP
               x_sol = {}
               y_sol = {}
               for i in xindex.keys():
                   x_sol[i] = x[i].X
               for i in yindex.keys():
                   y_sol[i] = y[i].X
                   
               Smodel = Model()
               
               sta = Smodel.addVars(xindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='sta') 
               ET_m = Smodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET_m')  
               LT_m = Smodel.addVars(yindex.keys(), lb=0, ub=120,vtype=GRB.CONTINUOUS, name='LT_m')   
               
               w_m = Smodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w_m') 
               WT_m = Smodel.addVars(windex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='WT_m') 
               ln_m = Smodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln_m')
               Lta_m = Smodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta_m')
               
               ta_m = Smodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta_m')  
               td_m = Smodel.addVars(tindex.keys(), lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td_m')  
               u1_m = Smodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1_m')
               u2_m = Smodel.addVars(vindex.keys(), vtype=GRB.BINARY, name='u2_m')
               u3_m = Smodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3_m')
               
               #set objective
               expr = LinExpr()
               for i in xindex.keys():
                    expr.addTerms(c1*tt[i]*x_sol[i], sta[i])    
               for i in pindex.keys():
                   expr.addTerms(pindex[i]*x_sol[i[0],i[1]], ln_m[i])
               for i in Vpindex.keys():
                   expr.addTerms(Vpindex[i]*y_sol[i], w_m[i])
               for i in Vdindex.keys():
                   expr.addTerms(Vdindex[i]*y_sol[i], ET_m[i])
               for i in yindex.keys():
                   expr.addTerms(Lyindex[i]*y_sol[i], LT_m[i])
                   expr.addConstant(yfindex[i]*(1-y_sol[i]))
               
               Smodel.setObjective(expr,GRB.MAXIMIZE)     

               #constraints
               Smodel.addConstr(sta.sum('*','*') <= UN)
               
               #linearization constraints
               for i in Vpd:
                   for j in Requests.keys():
                       if i == Requests[j][0]:
                           Smodel.addConstr(ta_m[i]-Requests[j][3] <= LT_m[i])
                           Smodel.addConstr(LT_m[i] <= ta_m[i]-Requests[j][3]+u2_m[i]*M)
                           Smodel.addConstr(LT_m[i] <= (1-u2_m[i])*M)
                           if i in Vd:
                               Smodel.addConstr(Requests[j][2]-ta_m[i] <= ET_m[i])
                               Smodel.addConstr(ET_m[i] <= Requests[j][2]-ta_m[i]+u1_m[i]*M)
                               Smodel.addConstr(ET_m[i] <= (1-u1_m[i])*M)
                           break
               #service time constraints
               for i in Vp:
                   for j in Vd:
                       Smodel.addConstr(ta_m[i] <= ta_m[j])
               
               Smodel.addConstr(ta_m[0] == 0)
               for i in V:
                   Smodel.addConstr(td_m[i] == ta_m[i]+s[i])                     
               
               #waiting time constraints
               for i in windex.keys():
                   Smodel.addConstr(w_m[i[1]] <= WT_m[i]+M*(1-x_sol[i]))
                   Smodel.addConstr(w_m[i[1]] >= WT_m[i]-M*(1-x_sol[i]))
                   
               #arrival time constraints   
               for i in xindex.keys():
                   expr = LinExpr() 
                   for j in Lpindex.keys():
                       if i[0] == j[0] and i[1] == j[1]:
                           expr.addTerms(Lpindex[j], ln_m[j])
                   if i[1] in Vp:
                       Smodel.addConstr(td_m[i[0]]+expr+sta[i]*tt[i]+w_m[i[1]] <= ta_m[i[1]]+M*(1-x_sol[i]))  
                       for k in Requests.keys():
                           if i[1] == Requests[k][0]:
                                Smodel.addConstr(Requests[k][2]-(td_m[i[0]]+expr+sta[i]*tt[i]) <= WT_m[i])
                                Smodel.addConstr(WT_m[i] <= Requests[k][2]-(td_m[i[0]]+expr+sta[i]*tt[i])+u3_m[i]*M)
                                Smodel.addConstr(WT_m[i] <= (1-u3_m[i])*M)
                   else:
                       Smodel.addConstr(td_m[i[0]]+expr+sta[i]*tt[i] <= ta_m[i[1]]+M*(1-x_sol[i]))  
                   
               #maximum operating time constraints
               exprc = LinExpr()
               for i in Lpindex.keys():
                   exprc.addTerms(Lpindex[i]*x_sol[i[0],i[1]], ln_m[i])    
               for i in xindex.keys():
                   exprc.addTerms(tt[i]*x_sol[i], sta[i])
               for i in Vpindex.keys():
                   exprc.addTerms(y_sol[i], w_m[i])
               for i in yindex.keys():
                   exprc.addConstant(s[i]*y_sol[i])
               Smodel.addConstr(exprc+td_m[0] == ta_m[2*N+1])    
               Smodel.addConstr(ta_m[2*N+1] <= Tmax)


               #linearization constraints for travel times
               for i in xindex.keys():   
                   Smodel.addConstr(ln_m.sum(i[0], i[1], '*') == 1)
                   Smodel.addConstr(Lta_m.sum(i[0], i[1], '*') == 1)
                   expr = LinExpr()
                   for tr in dpindex.keys():
                       if i[0] == tr[0] and i[1] == tr[1]:
                               expr.addTerms(dpindex[tr], ln_m[tr])
                   Smodel.addConstr(expr == td_m[i[0]])
               
               for i in xindex.keys():
                   for tr in Nindex.keys():
                       if i==tr:
                           TN = int(Nindex[tr])  
                           for n in range(1,TN+1):
                               if n==1:
                                   Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n])
                               elif n>=2 and n<=TN-1:
                                   Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n]+Lta_m[i[0],i[1],n-1])
                               else:
                                   Smodel.addConstr(ln_m[i[0],i[1],n] <= Lta_m[i[0],i[1],n-1])
                           break
              
               Smodel.optimize()
               if Smodel.status == GRB.OPTIMAL:
                   if Smodel.ObjVal < UB: 
                      UB = Smodel.ObjVal
                      x_opt = {}
                      y_opt = {}
                      sta_opt = {}
                      for i in xindex.keys():
                          if x_sol[i] == 1:
                              x_opt[i] = x_sol[i]
                          if sta[i].X > 0:
                              sta_opt[i]= sta[i].X
                          
                      for i in yindex.keys():
                          if y_sol[i] == 1:
                              y_opt[i] = y_sol[i]
                      ta_sol = {}
                      td_sol = {}
                      w_sol = {}
                      ET_sol = {}
                      LT_sol = {} 
                      for i in tindex.keys():
                          ta_sol[i] = ta_m[i].X
                          td_sol[i] = td_m[i].X
                      for i in Vpindex.keys():
                          w_sol[i] = w_m[i].X
                      for i in Vdindex.keys():
                          ET_sol[i] = ET_m[i].X
                      for i in yindex.keys():
                          LT_sol[i] = LT_m[i].X
               print('\nObj(subproblem): {}'.format(Smodel.ObjVal), end='\t | ')
               print('\nUB (iter {}): {}'.format(iter_cnt, UB), end='\t | ')
               Gap = round(100 * (UB - LB) / UB, 2)
               print('Gap: {} %  '.format(Gap), end='\t')
               pub.append(UB)
               plb.append(LB)
               piter.append(iter_cnt)
               
               
    # iteration terminates            
    print('\nPath:', x_opt)
    print('\nNode visited:', y_opt)  
    print('\nDisturbance coefficient:', sta_opt)
    print('\nArrive time:', ta_sol)
    print('\nDepature time:', td_sol)
    print('\nWaiting time:', w_sol)
    print('\nEarly time:', ET_sol)
    print('\nDelay time:', LT_sol)      
    
    end_time = time.time()  
    elapsed_time = end_time - start_time
    print('\nsolve time:{}'.format(elapsed_time))
    print(pub)
    print(plb)
    
    plt.plot(piter, pub, label='UB')
    plt.plot(piter, plb, label='LB')
    plt.title("LB-UB")
    plt.xlabel("iteration")
    plt.ylabel("Obj")

    plt.legend()
    plt.show()





except GurobiError as exception:
    print('Error code ' + str(exception.errno) + ": " + str(exception))

except AttributeError:
    print('Encountered an attribute error')




