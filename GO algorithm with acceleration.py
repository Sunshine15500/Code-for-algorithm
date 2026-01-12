###################################GO algorihtm wiht acceleration##############################

from gurobipy import *
import matplotlib.pyplot as plt
import numpy as np
import xlrd
import time
from collections import OrderedDict  # OrderedDict 有序字典，记住元素被添加的顺序


def ReadData(DataPath, Requests, Traveltime):
    print("ReadData !")
    data = xlrd.open_workbook(DataPath)
    table = data.sheets()[0]
    nrows = table.nrows  # 将第一个表格中的数据存储到一个名为Requests的有序字典中
    count = 1

    for i in range(1, nrows):
        row = table.row_values(i)
        if row[0] not in Requests.keys():  # 每行数据的第一列作为字典的键，对应的值是一个列表，
            Requests[row[0]] = [count, row[1], row[2], row[3], row[4], row[5]]
            count = count + 1

    table = data.sheets()[1]
    nrows = table.nrows
    count = 1
    for i in range(1, nrows):
        row = table.row_values(i)
        if row[0] not in Traveltime.keys():
            Traveltime[row[0]] = [count, row[1], row[2], row[3], row[4], row[5], row[6], row[7], row[8], row[9], \
                                  row[10], row[11], row[12], row[13], row[14], row[15], row[16], row[17], row[18],
                                  row[19], \
                                  row[20]]  # 测试用
            count = count + 1


try:
    start_time = time.time()

    DataPath = 'ins_8.xls'
    Requests = OrderedDict()
    Traveltime = OrderedDict()
    ReadData(DataPath, Requests, Traveltime)

    N = 8
    Tmax = 120
    s=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
    ss = sum(s)

    c1 = 8
    Cwat = 8
    cpre = 6
    cdel = 10
    c3 = 100

    UN = 5
    M = 200

    LB = -np.inf
    UB = np.inf
    iter_cnt = 0
    max_iter = 100

    V = []
    Vp = []
    Vd = []
    Vpd = []

    pub = [UB];
    plb = [LB];
    piter = [0]

    xindex = {}
    vindex = {}
    yindex = {}
    yfindex = {}
    Eyindex = {}
    Lyindex = {}

    pindex = {}
    Lpindex = {}
    Laindex = {}
    dpindex = {}
    Nindex = {}
    tt = {}
    windex = {}
    Vpindex = {}
    Vdindex = {}

    for i in range(2 * N + 2):
        V.append(i)
        if i != 0 and i != 2 * N + 1:
            Vpd.append(i)

    for i in range(1, N + 1):
        Vp.append(i)
        Vpindex[i] = Cwat
    for i in range(N + 1, 2 * N + 1):
        Vd.append(i)

    for tr in Traveltime.keys():
        i = int(Traveltime[tr][1])
        j = int(Traveltime[tr][2])
        xindex[i, j] = 0

    for i in xindex.keys():
        if i[1] in Vp:
            windex[i] = 0

    for i in Vpd:
        vindex[i] = 0

    for i in Vpd:
        for j in Requests.keys():
            if i == Requests[j][0]:
                yindex[i] = (-c3) * Requests[j][5]
                yfindex[i] = c3 * Requests[j][5]
                Lyindex[i] = cdel * Requests[j][4]
                if i in Vd:
                    Vdindex[i] = cpre * Requests[j][4]
                break

    for i in xindex.keys():
        for tr in Traveltime.keys():
            if i[0] == Traveltime[tr][1] and i[1] == Traveltime[tr][2]:
                TN = int(Traveltime[tr][4])  # 断点数
                Nindex[i] = TN
                tt[i] = Traveltime[tr][3]  # 不确定行驶时间偏差部分
                for n in range(1, TN + 1):
                    pindex[i[0], i[1], n] = (Traveltime[tr][12 + n]) * c1  # 12表示第一个断点行驶时间值对应的前一列
                    Lpindex[i[0], i[1], n] = Traveltime[tr][12 + n]  # 断点值
                    dpindex[i[0], i[1], n] = Traveltime[tr][4 + n]  # 断点集
                    if n <= TN - 1:
                        Laindex[i[0], i[1], n] = 0
                break

    Lmodel = Model()

    p = Lmodel.addVars(pindex.keys(), lb=0, ub=1, obj=pindex, vtype=GRB.CONTINUOUS, name='p')  # 变量p_ijn
    Ey = Lmodel.addVars(Vdindex.keys(), lb=0, ub=120, obj=Vdindex, vtype=GRB.CONTINUOUS, name='Ey')  # 变量Ey_i
    Ly = Lmodel.addVars(Lyindex.keys(), lb=0, ub=120, obj=Lyindex, vtype=GRB.CONTINUOUS, name='Ly')  # 变量Ly_i
    y = Lmodel.addVars(yindex.keys(), obj=yindex, vtype=GRB.BINARY, name='y')  # 变量y_i
    yf = Lmodel.addVars(yfindex.keys(), lb=1, ub=1, obj=yfindex, vtype=GRB.BINARY, name='yf')  # 辅助变量
    Wt = Lmodel.addVars(Vpindex.keys(), lb=0, ub=120, obj=Vpindex, vtype=GRB.CONTINUOUS, name='Wt')  # 变量Wt_i

    x = Lmodel.addVars(xindex.keys(), vtype=GRB.BINARY, name='x')  # 变量x_ij
    ET = Lmodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET')  # 变量T_i
    LT = Lmodel.addVars(vindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LT')  # 变量LT_i
    w = Lmodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w')  # 变量w_i
    WT = Lmodel.addVars(windex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='WT')  # 变量WT_i

    ta = Lmodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta')
    td = Lmodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td')

    ln = Lmodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln')
    Lta = Lmodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta')

    u1 = Lmodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1')
    u2 = Lmodel.addVars(yindex.keys(), vtype=GRB.BINARY, name='u2')
    u3 = Lmodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3')

    # z1混整项线性化约束
    for tp in pindex.keys():
        Lmodel.addConstr(p[tp] <= ln[tp])
        Lmodel.addConstr(p[tp] >= ln[tp] - (1 - x[tp[0], tp[1]]))
        Lmodel.addConstr(p[tp] <= x[tp[0], tp[1]])

    # z2混整项及max线性化约束
    for i in Vpd:
        for j in Requests.keys():
            if i == Requests[j][0]:
                Lmodel.addConstr(ta[i] - Requests[j][3] <= LT[i])
                Lmodel.addConstr(LT[i] <= ta[i] - Requests[j][3] + u2[i] * M)
                Lmodel.addConstr(LT[i] <= (1 - u2[i]) * M)
                if i in Vd:
                    Lmodel.addConstr(Requests[j][2] - ta[i] <= ET[i])
                    Lmodel.addConstr(ET[i] <= Requests[j][2] - ta[i] + u1[i] * M)
                    Lmodel.addConstr(ET[i] <= (1 - u1[i]) * M)
                break

    for i in Vdindex.keys():
        Lmodel.addConstr(Ey[i] <= ET[i])
        Lmodel.addConstr(Ey[i] >= ET[i] - M * (1 - y[i]))  # ETi与yi的线性化约束
        Lmodel.addConstr(Ey[i] <= M * y[i])

    for i in yindex.keys():
        Lmodel.addConstr(Ly[i] <= LT[i])
        Lmodel.addConstr(Ly[i] >= LT[i] - M * (1 - y[i]))  # LTi与yi的线性化约束
        Lmodel.addConstr(Ly[i] <= M * y[i])

    for i in Vpindex.keys():
        Lmodel.addConstr(Wt[i] <= w[i])
        Lmodel.addConstr(Wt[i] >= w[i] - M * (1 - y[i]))  # wi与yi的线性化约束
        Lmodel.addConstr(Wt[i] <= M * y[i])

        # 车辆从场站0出发，必修回到场站2n+1
    Lmodel.addConstr(x.sum(0, '*') == 1)
    Lmodel.addConstr(x.sum('*', 2 * N + 1) == 1)

    # 车辆到达站点后必需离开
    for j in Vpd:
        Lmodel.addConstr(x.sum('*', j) - x.sum(j, '*') == 0)
        Lmodel.addConstr(x.sum('*', j) == y[j])
    for i in Vp:
        Lmodel.addConstr(y[i] == y[i + N])

    # 服务顺序约束
    for i in Vp:
        for j in Vd:
            Lmodel.addConstr(ta[i] <= ta[j])

    Lmodel.addConstr(ta[0] == 0)
    for i in V:
        Lmodel.addConstr(td[i] == ta[i] + s[i])  # 出发时间=到达时间+服务时间

    # 等待时间约束
    for i in windex.keys():
        Lmodel.addConstr(w[i[1]] <= WT[i] + M * (1 - x[i]))
        Lmodel.addConstr(w[i[1]] >= WT[i] - M * (1 - x[i]))
    # 相邻两点间到达时间约束
    for i in xindex.keys():
        expr = LinExpr()
        for j in Lpindex.keys():
            if i[0] == j[0] and i[1] == j[1]:
                expr.addTerms(Lpindex[j], ln[j])
        if i[1] in Vp:
            Lmodel.addConstr(td[i[0]] + expr + w[i[1]] <= ta[i[1]] + M * (1 - x[i]))  # 相邻两站点间到达时间约束(上车站点——waiting time)
            for k in Requests.keys():
                if i[1] == Requests[k][0]:
                    Lmodel.addConstr(Requests[k][2] - (td[i[0]] + expr) <= WT[i])
                    Lmodel.addConstr(WT[i] <= Requests[k][2] - (td[i[0]] + expr) + u3[i] * M)
                    Lmodel.addConstr(WT[i] <= (1 - u3[i]) * M)
        else:
            Lmodel.addConstr(td[i[0]] + expr <= ta[i[1]] + M * (1 - x[i]))  # 相邻两站点间到达时间约束(下车站点)

    # 车辆最大行驶时间约束
    LLpindex_tupledict = {}
    LLpindex_tupledict = tupledict(Lpindex)
    expr = LinExpr()
    for i in yindex.keys():
        expr.addTerms(s[i], y[i])
    Lmodel.addConstr(
        td[0] + p.prod(LLpindex_tupledict) + expr + Wt.sum('*') == ta[2 * N + 1])  # 压缩车辆行驶时间，防止车辆在途中等待而不受到惩罚
    Lmodel.addConstr(ta[2 * N + 1] <= Tmax)

    # 分段线性行驶时间依赖函数的线性化约束
    for i in xindex.keys():
        Lmodel.addConstr(ln.sum(i[0], i[1], '*') == 1)
        Lmodel.addConstr(Lta.sum(i[0], i[1], '*') == 1)
        expr = LinExpr()
        for tr in dpindex.keys():
            if i[0] == tr[0] and i[1] == tr[1]:
                expr.addTerms(dpindex[tr], ln[tr])
        Lmodel.addConstr(expr == td[i[0]])

    for i in xindex.keys():
        for tr in Nindex.keys():
            if i == tr:
                TN = int(Nindex[tr])  # 断点数
                for n in range(1, TN + 1):
                    if n == 1:
                        Lmodel.addConstr(ln[i[0], i[1], n] <= Lta[i[0], i[1], n])
                    elif n >= 2 and n <= TN - 1:
                        Lmodel.addConstr(ln[i[0], i[1], n] <= Lta[i[0], i[1], n] + Lta[i[0], i[1], n - 1])
                    else:
                        Lmodel.addConstr(ln[i[0], i[1], n] <= Lta[i[0], i[1], n - 1])
                break

    DualReductions = 0
    # 记录求解开始时间
    start_time = time.time()
    # 设置Solution pool 的大小
    num_solutions = 10
    Lmodel.Params.PoolSolutions = num_solutions
    Lmodel.optimize()
    Lmodel.write("Lmodel.lp")

    if Lmodel.status == GRB.INFEASIBLE:
        print('Optimization was stopped with status %d' % Lmodel.status)
        # do IIS, find infeasible constraints
        Lmodel.computeIIS()
        for c in Lmodel.getConstrs():
            if c.IISConstr:
                print('%s' % c.constrName)

    elif Lmodel.status == GRB.OPTIMAL:
        print('-' * 20, 'Solved Successfully', '-' * 20)
        # 输出求解总用时
        print(f'Solve Time: {time.time() - start_time} s')
        # 求解松弛问题后，更新下界
        LB = max(LB, Lmodel.ObjVal)
        print('Lower bound:', LB)
        solution_count = Lmodel.SolCount  # 获取求解池中可行解的数量
        if num_solutions > solution_count:
            num_solutions = solution_count
        # 获取Solution Pool中前五个可行解
        x_sol = {}
        y_sol = {}
        # obj_sol = {}
        for i in range(num_solutions):
            Lmodel.Params.SolutionNumber = i
            # obj_sol[i] = Lmodel.PoolObjVal
            for j in xindex.keys():
                x_sol[j[0], j[1], i] = x[j].Xn
            for k in yindex.keys():
                y_sol[k, i] = y[k].Xn

    for numsol in range(num_solutions):

        Umodel = Model()

        sta = Umodel.addVars(xindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='sta')  # 扰动系数sta_ij
        ET_m = Umodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET_m')
        LT_m = Umodel.addVars(yindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LT_m')  # 变量LT_i

        w_m = Umodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w_m')  # 变量w_i
        WT_m = Umodel.addVars(windex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='WT_m')  # 变量WT_i
        ln_m = Umodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln_m')
        Lta_m = Umodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta_m')

        ta_m = Umodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta_m')  # 到站时间
        td_m = Umodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td_m')  # 出发时间
        u1_m = Umodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1_m')
        u2_m = Umodel.addVars(yindex.keys(), vtype=GRB.BINARY, name='u2_m')
        u3_m = Umodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3_m')

        # 设置目标函数
        expr = LinExpr()
        for i in xindex.keys():
            expr.addTerms(c1 * tt[i] * x_sol[i[0], i[1], numsol], sta[i])
        for i in pindex.keys():
            expr.addTerms(pindex[i] * x_sol[i[0], i[1], numsol], ln_m[i])
        for i in Vpindex.keys():
            expr.addTerms(Vpindex[i] * y_sol[i, numsol], w_m[i])
        for i in Vdindex.keys():
            expr.addTerms(Vdindex[i] * y_sol[i, numsol], ET_m[i])
        for i in yindex.keys():
            expr.addTerms(Lyindex[i] * y_sol[i, numsol], LT_m[i])
            expr.addConstant(yfindex[i] * (1 - y_sol[i, numsol]))
        Umodel.setObjective(expr, GRB.MAXIMIZE)  # 最大化

        # 保守度控制约束
        Umodel.addConstr(sta.sum('*', '*') <= UN)

        # max线性化约束
        for i in Vpd:
            for j in Requests.keys():
                if i == Requests[j][0]:
                    Umodel.addConstr(ta_m[i] - Requests[j][3] <= LT_m[i])
                    Umodel.addConstr(LT_m[i] <= ta_m[i] - Requests[j][3] + u2_m[i] * M)
                    Umodel.addConstr(LT_m[i] <= (1 - u2_m[i]) * M)
                    if i in Vd:
                        Umodel.addConstr(Requests[j][2] - ta_m[i] <= ET_m[i])
                        Umodel.addConstr(ET_m[i] <= Requests[j][2] - ta_m[i] + u1_m[i] * M)
                        Umodel.addConstr(ET_m[i] <= (1 - u1_m[i]) * M)
                    break
        # 服务顺序约束
        for i in Vp:
            for j in Vd:
                Umodel.addConstr(ta_m[i] <= ta_m[j])

        # 站点到达时间约束
        Umodel.addConstr(ta_m[0] == 0)
        for i in V:
            Umodel.addConstr(td_m[i] == ta_m[i] + s[i])  # 出发时间=到达时间+服务时间

        # 等待时间约束
        for i in windex.keys():
            Umodel.addConstr(w_m[i[1]] <= WT_m[i] + M * (1 - x_sol[i[0], i[1], numsol]))
            Umodel.addConstr(w_m[i[1]] >= WT_m[i] - M * (1 - x_sol[i[0], i[1], numsol]))
        # 相邻两站点间到达时间约束
        for i in xindex.keys():
            expr = LinExpr()
            for j in Lpindex.keys():
                if i[0] == j[0] and i[1] == j[1]:
                    expr.addTerms(Lpindex[j], ln_m[j])
            if i[1] in Vp:
                Umodel.addConstr(td_m[i[0]] + expr + sta[i] * tt[i] + w_m[i[1]] <= ta_m[i[1]] + M * (
                            1 - x_sol[i[0], i[1], numsol]))  # 相邻两站点间到达时间约束(上车站点——waiting time)
                for k in Requests.keys():
                    if i[1] == Requests[k][0]:
                        Umodel.addConstr(Requests[k][2] - (td_m[i[0]] + expr + sta[i] * tt[i]) <= WT_m[i])
                        Umodel.addConstr(WT_m[i] <= Requests[k][2] - (td_m[i[0]] + expr + sta[i] * tt[i]) + u3_m[i] * M)
                        Umodel.addConstr(WT_m[i] <= (1 - u3_m[i]) * M)
            else:
                Umodel.addConstr(td_m[i[0]] + expr + sta[i] * tt[i] <= ta_m[i[1]] + M * (
                            1 - x_sol[i[0], i[1], numsol]))  # 相邻两站点间到达时间约束(下车站点)

        # 车辆最大行驶时间约束
        exprc = LinExpr()
        for i in Lpindex.keys():
            exprc.addTerms(Lpindex[i] * x_sol[i[0], i[1], numsol], ln_m[i])
        for i in xindex.keys():
            exprc.addTerms(tt[i] * x_sol[i[0], i[1], numsol], sta[i])
        for i in Vpindex.keys():
            exprc.addTerms(y_sol[i, numsol], w_m[i])
        for i in yindex.keys():
            exprc.addConstant(s[i] * y_sol[i, numsol])
        Umodel.addConstr(exprc + td_m[0] == ta_m[2 * N + 1])  # 待更新约束
        Umodel.addConstr(ta_m[2 * N + 1] <= Tmax)

        # 分段线性行驶时间依赖函数的线性化约束
        for i in xindex.keys():
            Umodel.addConstr(ln_m.sum(i[0], i[1], '*') == 1)
            Umodel.addConstr(Lta_m.sum(i[0], i[1], '*') == 1)
            expr = LinExpr()
            for tr in dpindex.keys():
                if i[0] == tr[0] and i[1] == tr[1]:
                    expr.addTerms(dpindex[tr], ln_m[tr])
            Umodel.addConstr(expr == td_m[i[0]])

        for i in xindex.keys():
            for tr in Nindex.keys():
                if i == tr:
                    TN = int(Nindex[tr])  # 断点数
                    for n in range(1, TN + 1):
                        if n == 1:
                            Umodel.addConstr(ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n])
                        elif n >= 2 and n <= TN - 1:
                            Umodel.addConstr(ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n] + Lta_m[i[0], i[1], n - 1])
                        else:
                            Umodel.addConstr(ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n - 1])
                    break

        Umodel.optimize()
        Umodel.write("Umodel.lp")
        # Umodel.computeIIS()

        if Umodel.status == GRB.INFEASIBLE:
            print('Optimization was stopped with status %d' % Lmodel.status)
            # do IIS, find infeasible constraints
            Umodel.computeIIS()
            for c in Umodel.getConstrs():
                if c.IISConstr:
                    print('%s' % c.constrName)
            LB = np.inf

        elif Umodel.status == GRB.OPTIMAL:
            print('-' * 20, 'Solved Successfully', '-' * 20)
            print('obj: %g' % Umodel.ObjVal)  # 输出目标函数值

            if Umodel.ObjVal < UB:
                UB = Umodel.ObjVal
                solution_incum1 = {}
                solution_incum2 = {}
                for i in xindex.keys():
                    solution_incum1[i] = x_sol[i[0], i[1], numsol]
                for i in yindex.keys():
                    solution_incum2[i] = y_sol[i, numsol]

                sol_ta = {}
                sol_td = {}
                sol_w = {}
                sol_ET = {}
                sol_LT = {}
                sol_sta = {}

                for i in range(0, 2 * N + 2):
                    sol_ta[i] = ta_m[i].X
                    sol_td[i] = td_m[i].X
                for i in yindex.keys():
                    sol_LT[i] = LT_m[i].X
                for i in Vpindex.keys():
                    sol_w[i] = w_m[i].X
                for i in Vdindex.keys():
                    sol_ET[i] = ET_m[i].X
                for i in xindex.keys():
                    sol_sta[i] = sta[i].X
    # 记录更新后的上下界
    pub.append(UB)
    plb.append(LB)
    piter.append(iter_cnt)
    Gap = round(100 * (UB - LB) / UB, 2)
    print('Upper bound:', UB)
    print('Gap: {} %  '.format(Gap), end='\t')

    while (LB < UB and iter_cnt <= max_iter):
        iter_cnt += 1
        print('\n iter : {} '.format(iter_cnt), end='\t | ')
        if Umodel.status == GRB.INFEASIBLE:
            print('Optimization was stopped with status %d' % Umodel.status)
            LB = np.inf
            continue  # 中止当前迭代，并且不执行剩下的循环体中的代码，直接进入下一次循环
        elif Umodel.status == GRB.OPTIMAL:
            # 对LB问题添加剔除当前最优解约束
            for numsol in range(num_solutions):
                A = {}
                B = {}
                for i in xindex.keys():
                    if x_sol[i[0], i[1], numsol] == 1:
                        A[i] = 0
                for i in yindex.keys():
                    if y_sol[i, numsol] == 1:
                        B[i] = 0

                expra = LinExpr()
                for i in xindex.keys():
                    if i in A.keys():
                        expra.addTerms(-1, x[i])
                    else:
                        expra.addTerms(1, x[i])
                expra.addConstant(len(A))

                exprb = LinExpr()
                for i in yindex.keys():
                    if i in B.keys():
                        exprb.addTerms(-1, y[i])
                    else:
                        exprb.addTerms(1, y[i])
                exprb.addConstant(len(B))
                Lmodel.addConstr(expra + exprb >= 1)
            # 剔除所有次优解后优化模型
            # 设置Solution pool 的大小
            num_solutions = 10
            Lmodel.Params.PoolSolutions = num_solutions
            Lmodel.optimize()
            Lmodel.write("Lmodel1.lp")
            if Lmodel.status == GRB.INFEASIBLE:
                print('Optimization was stopped with status %d' % Lmodel.status)
                Lmodel.computeIIS()
                for c in Lmodel.getConstrs():
                    if c.IISConstr:
                        print('%s' % c.constrName)
            elif Lmodel.status == GRB.OPTIMAL:
                LB = max(LB, Lmodel.ObjVal)
                print('Lower bound:', LB)
                solution_count = Lmodel.SolCount  # 获取求解池中可行解的数量
                if num_solutions > solution_count:
                    num_solutions = solution_count
                # 获取Solution Pool中前五个可行解
                x_sol = {}
                y_sol = {}
                # obj_sol = {}
                for i in range(num_solutions):
                    Lmodel.Params.SolutionNumber = i
                    # obj_sol[i] = Lmodel.PoolObjVal
                    for j in xindex.keys():
                        x_sol[j[0], j[1], i] = x[j].Xn
                    for k in yindex.keys():
                        y_sol[k, i] = y[k].Xn

                for numsol in range(num_solutions):

                    Umodel = Model()

                    sta = Umodel.addVars(xindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='sta')  # 扰动系数sta_ij
                    ET_m = Umodel.addVars(Vdindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='ET_m')
                    LT_m = Umodel.addVars(yindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='LT_m')  # 变量LT_i

                    w_m = Umodel.addVars(Vpindex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='w_m')  # 变量w_i
                    WT_m = Umodel.addVars(windex.keys(), lb=0, ub=120, vtype=GRB.CONTINUOUS, name='WT_m')  # 变量WT_i
                    ln_m = Umodel.addVars(pindex.keys(), lb=0, ub=1, vtype=GRB.CONTINUOUS, name='ln_m')
                    Lta_m = Umodel.addVars(Laindex.keys(), vtype=GRB.BINARY, name='Lta_m')

                    ta_m = Umodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='ta_m')  # 到站时间
                    td_m = Umodel.addVars(2 * N + 2, lb=0, ub=150, vtype=GRB.CONTINUOUS, name='td_m')  # 出发时间
                    u1_m = Umodel.addVars(Vdindex.keys(), vtype=GRB.BINARY, name='u1_m')
                    u2_m = Umodel.addVars(yindex.keys(), vtype=GRB.BINARY, name='u2_m')
                    u3_m = Umodel.addVars(windex.keys(), vtype=GRB.BINARY, name='u3_m')

                    # 设置目标函数
                    expr = LinExpr()
                    for i in xindex.keys():
                        expr.addTerms(c1 * tt[i] * x_sol[i[0], i[1], numsol], sta[i])
                    for i in pindex.keys():
                        expr.addTerms(pindex[i] * x_sol[i[0], i[1], numsol], ln_m[i])
                    for i in Vpindex.keys():
                        expr.addTerms(Vpindex[i] * y_sol[i, numsol], w_m[i])
                    for i in Vdindex.keys():
                        expr.addTerms(Vdindex[i] * y_sol[i, numsol], ET_m[i])
                    for i in yindex.keys():
                        expr.addTerms(Lyindex[i] * y_sol[i, numsol], LT_m[i])
                        expr.addConstant(yfindex[i] * (1 - y_sol[i, numsol]))
                    Umodel.setObjective(expr, GRB.MAXIMIZE)  # 最大化

                    # 保守度控制约束
                    Umodel.addConstr(sta.sum('*', '*') <= UN)
                    Umodel.addConstr(sta.sum(0, 2 * N + 1) == 0)

                    # max线性化约束
                    for i in Vpd:
                        for j in Requests.keys():
                            if i == Requests[j][0]:
                                Umodel.addConstr(ta_m[i] - Requests[j][3] <= LT_m[i])
                                Umodel.addConstr(LT_m[i] <= ta_m[i] - Requests[j][3] + u2_m[i] * M)
                                Umodel.addConstr(LT_m[i] <= (1 - u2_m[i]) * M)
                                if i in Vd:
                                    Umodel.addConstr(Requests[j][2] - ta_m[i] <= ET_m[i])
                                    Umodel.addConstr(ET_m[i] <= Requests[j][2] - ta_m[i] + u1_m[i] * M)
                                    Umodel.addConstr(ET_m[i] <= (1 - u1_m[i]) * M)
                                break
                    # 服务顺序约束
                    for i in Vp:
                        for j in Vd:
                            Umodel.addConstr(ta_m[i] <= ta_m[j])

                    # 站点到达时间约束
                    Umodel.addConstr(ta_m[0] == 0)
                    for i in V:
                        Umodel.addConstr(td_m[i] == ta_m[i] + s[i])  # 出发时间=到达时间+服务时间

                    # 等待时间约束
                    for i in windex.keys():
                        Umodel.addConstr(w_m[i[1]] <= WT_m[i] + M * (1 - x_sol[i[0], i[1], numsol]))
                        Umodel.addConstr(w_m[i[1]] >= WT_m[i] - M * (1 - x_sol[i[0], i[1], numsol]))
                    # 相邻两站点间到达时间约束
                    for i in xindex.keys():
                        expr = LinExpr()
                        for j in Lpindex.keys():
                            if i[0] == j[0] and i[1] == j[1]:
                                expr.addTerms(Lpindex[j], ln_m[j])
                        if i[1] in Vp:
                            Umodel.addConstr(td_m[i[0]] + expr + sta[i] * tt[i] + w_m[i[1]] <= ta_m[i[1]] + M * (
                                        1 - x_sol[i[0], i[1], numsol]))  # 相邻两站点间到达时间约束(上车站点——waiting time)
                            for k in Requests.keys():
                                if i[1] == Requests[k][0]:
                                    Umodel.addConstr(Requests[k][2] - (td_m[i[0]] + expr + sta[i] * tt[i]) <= WT_m[i])
                                    Umodel.addConstr(
                                        WT_m[i] <= Requests[k][2] - (td_m[i[0]] + expr + sta[i] * tt[i]) + u3_m[i] * M)
                                    Umodel.addConstr(WT_m[i] <= (1 - u3_m[i]) * M)
                        else:
                            Umodel.addConstr(td_m[i[0]] + expr + sta[i] * tt[i] <= ta_m[i[1]] + M * (
                                        1 - x_sol[i[0], i[1], numsol]))  # 相邻两站点间到达时间约束(下车站点)

                    # 车辆最大行驶时间约束
                    exprc = LinExpr()
                    for i in Lpindex.keys():
                        exprc.addTerms(Lpindex[i] * x_sol[i[0], i[1], numsol], ln_m[i])
                    for i in xindex.keys():
                        exprc.addTerms(tt[i] * x_sol[i[0], i[1], numsol], sta[i])
                    for i in Vpindex.keys():
                        exprc.addTerms(y_sol[i, numsol], w_m[i])
                    for i in yindex.keys():
                        exprc.addConstant(s[i] * y_sol[i, numsol])
                    Umodel.addConstr(exprc + td_m[0] == ta_m[2 * N + 1])  # 待更新约束
                    Umodel.addConstr(ta_m[2 * N + 1] <= Tmax)

                    # 分段线性行驶时间依赖函数的线性化约束
                    for i in xindex.keys():
                        Umodel.addConstr(ln_m.sum(i[0], i[1], '*') == 1)
                        Umodel.addConstr(Lta_m.sum(i[0], i[1], '*') == 1)
                        expr = LinExpr()
                        for tr in dpindex.keys():
                            if i[0] == tr[0] and i[1] == tr[1]:
                                expr.addTerms(dpindex[tr], ln_m[tr])
                        Umodel.addConstr(expr == td_m[i[0]])

                    for i in xindex.keys():
                        for tr in Nindex.keys():
                            if i == tr:
                                TN = int(Nindex[tr])  # 断点数
                                for n in range(1, TN + 1):
                                    if n == 1:
                                        Umodel.addConstr(ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n])
                                    elif n >= 2 and n <= TN - 1:
                                        Umodel.addConstr(
                                            ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n] + Lta_m[i[0], i[1], n - 1])
                                    else:
                                        Umodel.addConstr(ln_m[i[0], i[1], n] <= Lta_m[i[0], i[1], n - 1])
                                break

                    Umodel.optimize()
                    Umodel.write("Umodel.lp")
                    # Umodel.computeIIS()

                    if Umodel.status == GRB.INFEASIBLE:
                        print('Optimization was stopped with status %d' % Lmodel.status)
                        # do IIS, find infeasible constraints
                        Umodel.computeIIS()
                        for c in Umodel.getConstrs():
                            if c.IISConstr:
                                print('%s' % c.constrName)
                        LB = np.inf

                    elif Umodel.status == GRB.OPTIMAL:
                        print('-' * 20, 'Solved Successfully', '-' * 20)
                        print('obj: %g' % Umodel.ObjVal)  # 输出目标函数值

                        if Umodel.ObjVal < UB:
                            UB = Umodel.ObjVal
                            solution_incum1 = {}
                            solution_incum2 = {}
                            for i in xindex.keys():
                                solution_incum1[i] = x_sol[i[0], i[1], numsol]
                            for i in yindex.keys():
                                solution_incum2[i] = y_sol[i, numsol]

                            sol_ta = {}
                            sol_td = {}
                            sol_w = {}
                            sol_ET = {}
                            sol_LT = {}
                            sol_sta = {}

                            for i in range(0, 2 * N + 2):
                                sol_ta[i] = ta_m[i].X
                                sol_td[i] = td_m[i].X
                            for i in yindex.keys():
                                sol_LT[i] = LT_m[i].X
                            for i in Vpindex.keys():
                                sol_w[i] = w_m[i].X
                            for i in Vdindex.keys():
                                sol_ET[i] = ET_m[i].X
                            for i in xindex.keys():
                                sol_sta[i] = sta[i].X
                # 记录每次迭代更新后的上下界
                print('\nUB (iter {}): {}'.format(iter_cnt, UB), end='\t | ')
                Gap = round(100 * (UB - LB) / UB, 2)
                print('Gap: {} %  '.format(Gap), end='\t')
                # 记录每次迭代的上下界
                pub.append(UB)
                plb.append(LB)
                piter.append(iter_cnt)

    ##############迭代结束，输出最优解###########
    print('\nthe number of iteration : {}'.format(iter_cnt))
    print('\nOptimal solution found !')
    print('Opt_Obj : {}'.format(UB))
    print('\n  **    optimal Solution  **  ')

    opt_solx = {}
    opt_soly = {}
    opt_sta = {}
    for i in xindex.keys():
        if solution_incum1[i] == 1:
            opt_solx[i] = solution_incum1[i]

    for i in yindex.keys():
        if solution_incum2[i] == 1:
            opt_soly[i] = solution_incum2[i]

    for i in xindex.keys():
        if sol_sta[i] > 0:
            opt_sta[i] = sol_sta[i]

    print('\nPath:', opt_solx)
    print('\nNode visited:', opt_soly)
    print('\nDisturbance coefficient:', opt_sta)
    print('\nArrive time:', sol_ta)
    print('\nDepature time:', sol_td)
    print('\nWaiting time:', sol_w)
    print('\nEarly time:', sol_ET)
    print('\nDelay time:', sol_LT)

    end_time = time.time()
    elapsed_time = end_time - start_time
    print('\nsolve time:{}'.format(elapsed_time))

    print(pub)
    print(plb)

    ###############绘图##################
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

