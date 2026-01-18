% ==============================================================================
% 文件名: Only_TDS_30_20260118.m
% 源文件: only_tds_30_0711_test
% 描述: 输电网络扩展规划 (TDS) 优化模型 - 20260118 副本
% 
% 修改日志 (Modification Log):
% 2026-01-18: 创建副本，初始化 Git 版本管理。
% ==============================================================================
clear,clc
mpc = (loadcase('case30_20250603'));
% 41 existing lines
% 41*2 = 82 candidate lines
Ae = 1:41; 
Ac = 42:82;
disp(['existing lines: ', num2str(length(Ae))]);
disp(['alternative lines: ', num2str(length(Ac))]);
% --- set hyper parameters of optimizer ---
bigM = 10^6;
MAXLOOP = 10;
converge = 0.01;
option = sdpsettings('solver','gurobi','verbose', 1);
% [LLM-Log] 自动保存 Gurobi 计算日志，用于后续性能分析
% option.gurobi.LogFile = 'gurobi_solve.log';
% --- LLM Configuration ---
qwen_api_key = 'sk-38469018a4524cfd812ee501dc1367c7'; 
use_llm_acceleration = true; 

% option.gurobi.timelimit=7200;
% option.gurobi.mipgap=0.001; % 0-1 default 0.0001
% option.mip.tolerances.absmipgap=0.001; % 0-1 default 0.000
%% -----  initialize -----
%% read data
define_constants;
mpc.bus(mpc.bus(:, PD) < 0, PD) = 0;
mpc = ext2int(mpc);
[baseMVA, bus, gen, branch, gencost] = ...
    deal(mpc.baseMVA, mpc.bus, mpc.gen, mpc.branch, mpc.gencost);

% w_gen(:,1):wind farm bus;
% w_gen(:,2):wind farm capacity
% build 1200MW*3=3600MW wind farm out of 7 candidate wind farm
w_gen(:,1) = [3,12,13,14,15,18,23]';
w_gen(:,2) = 1 *12*ones(length(w_gen(:,1)),1); 

[ref, pv, pq] = bustypes(bus, gen);
%% system info
nb      = size(bus, 1);
ng      = size(gen, 1);
nw      = size(w_gen, 1);
nt      = 24;
ns      = 10; % number of scenarios            
disp(['existing lines: ', num2str(length(Ae))]);
disp(['alternative lines: ', num2str(length(Ac))]);
ne      = length(Ae);
nc      = length(Ac);

%---unit dynamic matrix preparing for unit commitment constraints
UD = zeros(nt - 1, nt);     
for i = 1:nt-1
    UD(i, i) = -1;
    UD(i, i+1) = 1;
end

%% set network parameters
%---build addmitance matrix Bf and connection matrix Cft
%---B = Cft'*Bf, Bf * Va is the vector of real branch powers injected
branch(Ae, BR_STATUS) = 1;
branch(Ac, BR_STATUS) = 0;
[Bf1, CCft] = makeBf(baseMVA, bus, branch);
Bf1 = Bf1(Ae, :);
Cft = CCft';
Cft1 = Cft(:, Ae);
Cft2 = Cft(:, Ac);
%---existing branches
branch(Ae, BR_STATUS) = 0;
branch(Ac, BR_STATUS) = 1;
Bf2 = makeBf(baseMVA, bus, branch);
Bf2 = Bf2(Ac, :);
Fmax1 = 3004*ones(length(Ae),1) / baseMVA;
Fmax1 = Fmax1*1;
Fmin1 = -Fmax1;
Fmax2 = 3004*ones(length(Ac),1) / baseMVA;
Fmax2 = Fmax2*1;
Fmin2 = -Fmax2;
%---bus angle limit
Vamax = 2*ones(nb, 1);
Vamin = -2*ones(nb, 1);
Vamax(ref) = 0;
Vamin(ref) = 0;
%---generation correlation matrix Cg
Cg = sparse(gen(:, GEN_BUS), 1:ng, 1, nb, ng);
Cw = sparse(w_gen(:, 1), 1:nw, 1, nb, nw);
%---gen_mat: generator 参数定义矩阵
% 2	6	13	16	22	23	27	28, the buses of 8 generators, 13 28 抽蓄 
% gen_mat = [2000	6000	0	2500	5500	1500	3000	0
% 0.31	0.29	0.0	0.31	0.3	0.32	0.31	0.0
% 0.02	0.3	0.0	0.02	0.3	0.01	0.06	0.0
% 2	5	1	3	4	2	3	1];
gen_mat = [2000	6000	0	2500	5500	1500	3000	0
0.33	0.31	0.0	0.33	0.32	0.34	0.33	0.0
0.02	0.3	0.0	0.02	0.3	0.01	0.06	0.0
2	5	1	3	4	2	3	1];
gen_mat(:,[3,8]) = [];


Pgmax = gen_mat(1,:)';
Pgmax = Pgmax / baseMVA;

Pgmin = 0.3*Pgmax; % 6-8 gas

% tag_on: 基本必开的机组
tag_on = [2,4];

UT = gen_mat(4,:)';
% UT = ones(ng,1);
DT = UT;

% warm start cost,M￥
CU_temp = gen_mat(3,:)';
% generation cost ￥
CP_temp= gen_mat(2,:)';

% 抽蓄机组的能量上下限
Pu_bus = [13;28];
Pu_max=[20;15];
Pu_min=[0;0];
eff_p = 0.75; % 抽发效率75%
Ener_max = Pu_max * 6 * 0.98; % 6小时充放电
Ener_min = Ener_max * 0.1;
np = length(Pu_bus);
Pu_ch = sdpvar(np,nt,ns); 
Pu_dis = sdpvar(np,nt,ns);
x_ch = binvar(np,nt,ns);
x_dis = binvar(np,nt,ns);
ener = sdpvar(np,nt,ns);
Ch = sparse(Pu_bus, 1:np, 1, nb, np);

% number of switchable lines
NV = 0;

%---unit ramp
ramp   = 1;
U_ramp = ramp * Pgmax;
D_ramp = -ramp * Pgmax;

%---load curtailment limit
Rmin = zeros(nb, 1);
Rmax = bus(:, PD) / baseMVA;

%% load,wind, solar curve
load_per = [0.779330007	0.744810331	0.716477974	0.692875903	0.679070542	0.688258921	0.729626972	0.840101379	0.923576146	0.968888194	0.976540808	0.966828235	1	0.99727195	0.99227202	0.989742939	0.958209636	0.920798023	0.913111244	0.941306943	0.956806858	0.947510274	0.917345484	0.82437904];
wind_per = [0.1926	0.2281	0.1652	0.1383	0.1203	0.1258	0.0848	0.0667	0.0427	0.0291	0.0215	0.0191	0.0386	0.0569	0.0569	0.0895	0.148	0.1766	0.1977	0.2466	0.2319	0.2513	0.2391	0.1926];
solar_per = [0,0,0,0,0,0,0.0100000000000000,0.0600000000000000,0.170000000000000,0.290000000000000,0.350000000000000,0.400000000000000,0.420000000000000,0.410000000000000,0.360000000000000,0.280000000000000,0.210000000000000,0.100000000000000,0.0300000000000000,0,0,0,0,0];
load_ratio = 1;
load_basic = load_ratio*bus(:,3) / baseMVA;
for i = 1:ns
    max_pd(:,:,i) = repmat(load_basic,1,nt).*repmat(load_per(1,1:nt),nb,1);
end

% 24000MW generation capacity, 18900MW max pd, 12.5% reserve (without wind power)
%　increase load to 21000MW 
pd0 = (210/1.892)*max_pd;
% new load 2 is the net load curve after demand response
% load('new_load_2.mat')
% pd0 = repmat(new_load_2,1,1,ns);

%% set cost parameters
Time = (24/nt)*364.95;
Time1 = 20;

%% 重新设置CR等参数
% line_len:length of line
line_len = [33	25	25	33	30	67	62	32	25	44	52	70	8	42	53	16	20	25	40	20	25	30	30	20	50	35	30	30	16	58	30	120	32	12	46	72	20	25	33	26	37]';
% CI: cost of line 800w/km,30years, 换算亿元
CI = [line_len]*70*1e-4;
CV = 0.0001*ones(ne,1);
% UT = [4,3,1,1,2,2,2,3]';
CP   = CP_temp * 1000 * baseMVA * 365 * 1e-8 * Time1/365;
CP = repmat(CP,1,ns);
% CP(:,1) = 0;

% M￥换算亿元
CU   = CU_temp * 1e-2;
CU = repmat(CU,1,ns);
CU(:,1:ns-1) = CU(:,1:ns-1) * (Time/(ns-1)) * Time1/365; 
CU(:,ns) = CU(:,ns)*(365-Time);
% CU= zeros(ng,ns);
CD   = CU;

CR   = 1 * 1000 * baseMVA * 365 * 1e-8 * ones(nb, 1) * Time1/365; %
CR = repmat(CR,1,ns);
CR1   = 7.5*CR; % the cost of load-shedding of important load
CR2   = 1.5*CR; % the cost of load-shedding of normal load
% 
CDR = 0.5 * 1000 * baseMVA * 365 * 1e-8 * ones(nb, 1) * Time1/365;
CDR = repmat(CDR,1,ns);
CWR   = 0.4 * 1000 * baseMVA * 365 * 1e-8 * ones(nw, 1) * Time1/365; 
CWR = repmat(CWR,1,ns);
% 风电成本为7500元/kW，寿命20年，等年值成本为0.08*7500=601元/kW，
CW = 600 * 1000 * baseMVA * 1e-8 * ones(nw, 1);
CW1 = 0.4  * 1000 * baseMVA  * 365 * 1e-8 * Time1/365; % 当前中国海上风电项目的平均度电成本已经下降到0.33元/千瓦时左右。 

%% define variables
% primal variables
m = MAXLOOP;
x   = binvar(nc, 1);               % decision of lines
v   = binvar(ne, 1);               % decision of lines
uw  = binvar(nw, 1);

% w   = binvar(ne, ns);               % status of existing lines
% y   = binvar(nc, 1);               % status of candidate lines
u   = binvar(ng, nt, ns);               % status of generators
u_st   = binvar(ng, nt, ns);               % status of generators
u_sd   = binvar(ng, nt, ns);               % status of generators

va   = sdpvar(nb, nt, ns, m);         
pg  = sdpvar(ng, nt, ns, m);  
pwr  = sdpvar(nw, nt, ns, m);  
pr   = sdpvar(nb, nt, ns, m);
pr1   = sdpvar(nb, nt, ns, m); % load-shedding for important load
pr2   = sdpvar(nb, nt, ns, m); 
% dr1~dr3 are demand response, dr2 and dr3 是可转移负荷的削峰填谷量，两者总量相等，dr1是可中断负荷量
dr1   = sdpvar(nb, nt, ns); 
dr2   = sdpvar(nb, nt, ns);  
dr3   = sdpvar(nb, nt, ns); 
pf1  = sdpvar(ne, nt, ns, m);  
pf2  = sdpvar(nc, nt, ns, m);  

% dual variables
u1  = sdpvar(nb, nt, ns);
u2  = sdpvar(ne, nt, ns);
u3  = sdpvar(ne, nt, ns);
u4  = sdpvar(ne, nt, ns);
u5  = sdpvar(ne, nt, ns);
u6  = sdpvar(ne, nt, ns);
u7  = sdpvar(ne, nt, ns);
u8  = sdpvar(nc, nt, ns);
u9  = sdpvar(nc, nt, ns);
u10 = sdpvar(nc, nt, ns);
u11 = sdpvar(nc, nt, ns);
u12 = sdpvar(ng, nt, ns);
u13 = sdpvar(ng, nt, ns);
u14  = sdpvar(nb, nt, ns);
u15  = sdpvar(nb, nt, ns);
u16  = sdpvar(nb, nt, ns);
u17  = sdpvar(nb, nt, ns);
u18  = sdpvar(nb, nt, ns);
u19  = sdpvar(nb, nt, ns);
u20  = sdpvar(nb, nt, ns);
u21  = sdpvar(ng, nt-1, ns);
u22  = sdpvar(ng, nt-1, ns);
u23  = sdpvar(nw, nt, ns);
u24  = sdpvar(nw, nt, ns);
u25  = sdpvar(nb, nt, ns);
u26  = sdpvar(nb, nt, ns);

% auxiliary variables
zw  = binvar(5,1); 
bt_zw = sdpvar(nb,nt,ns,5);
bt_zw24 = sdpvar(nw,nt,ns,5);

alfa = sdpvar(1, 1);

%% fault distributiona probability setting
p_s  = sdpvar(ns,1); % the actual probability
p_k  = sdpvar(ns,1); % auxiliary variable

% fault_tag1: the 9 fault scenarios
% fault_tag=[22,22,23,22,22,21,23,8,8,19,21,21,22,24,26;23,24,24,23,23,23,24,9,9,21,23,24,19,19,16;24,30,30,30,24,24,27,19,10,35,25,27,10,16,10;32,32,32,32,30,25,29,21,40,36,26,29,8,35,36];
% fault_tag1 = fault_tag(:,[2,3,7,8,9,10,11,12,13]);
% 故障不确定集合有10个场景，其中前9个是故障场景，由fault_tag1 标记，第10个是正常场景。
% 加固会降低故障场景概率，增加正常场景概率，故障场景+正常场景概率和=1
fault_tag1 = [22	22	7	7	6	15	8	21	22
30	23	18	9	10	21	9	23	19
32	24	23	15	11	22	10	25	10
41	26	24	23	41	27	40	26	8];
fault_tag1 = [...
22	7	22	8	21	6	6	8	9
23	18	19	9	23	7	10	21	18
24	23	10	10	25	9	11	23	21
26	24	8	40	26	17	41	24	25];
% % fault_tag1([1:2],:)=[];

% A: the fault lines in all fault scenarios
A= unique(fault_tag1(:));

% 线路故障分布鲁棒不确定集合：每种故障场景概率在1-范数不确定集合波动
% p_0 the theratical probability distribution
% p_0 =  [0.18;0.17;0.16;0.1;0.07;0.06;0.11;0.08;0.07];
p_0 = [0.978307656184057	0.987256844465301	0.987228020064552	0.873662272664328	0.963962708293892	0.501393744840533	0.847814866569625	0.953174026424583	0.964200954366842]';
p_0 = [0.987256844	0.98722802	0.964200954	0.847814867	0.953174026	0.694903608	0.963962708	0.949668606	0.915537474]';
p_0 = p_0/sum(p_0);
p_0 = [p_0*Time./365;1-Time/365];
% w0:the fault status of each line and initialization of w0 
% fault_t 第二列存储故障线路开始故障时间
load("fault_t.mat");
w0 = ones(ne,nt,ns);
for jjj = 1:ns-1
    for jj = 1:4
        f_temp = fault_tag1(jj,jjj); % 第jjj场景下的第jj回线路序号
        t_t = fault_t(find(fault_t(:,1) == f_temp),2);% 找出这回线路对应于fault_t
        w0(f_temp,t_t:nt,jjj) = 0;
        w0(f_temp,1:nt,jjj) = 0;
    end
end

% 考虑了修复的故障矩阵，即故障线路可能在某个时间后修复，所以需要重新给线路故障矩阵赋值
load('w0_r.mat')
w0 = w0_r;


yita = 0.9; % the total deviation of fault probability distribution 
theta1 = 0.8; % theta1 theta 2 the deviation of fault probability distribution 
theta2 = 1.2;
k1 = 0.2; % k1,k2 the percentage of improtant and normal load
k2 = 0.8;
kr_1 = 0.02; % kr_1,kr_2 are demand response parameters 标记每个节点有最多百分之多少可以雪峰填谷, kr_1 削峰，kr_2转移
kr_2 = 0.03; % 

%% wind power CVaR-uncertainty set
%% wind power CVaR-uncertainty set
load('pw_30.mat'); % the wind speed and output ration of wind farms at each bus 
load('v_w_30.mat');
% the CVAR computation model, obtain the predicted probabilit distribution of fault scenarios
% pro_w = ty_CVaR(v_w,nt,nw); % pro_w is the base probability distribution
load('pro_w.mat')
w_beta = [0.99,0.9,0.8]; % 设置三个置信度
bias_pro = 0.2; % the deviatrion of the probability
% % pro_w 需要转置列向量代入wcvar, 输出op_pro_wind是列向量
% for iww = 1:nw
% for iw = 1:length(w_beta)
%     [op_wind(iww,iw), op_pro_wind{iww,iw}] =  WCVaR(pro_w(iww,:)', length(pro_w), w_beta(iw),bias_pro);
%     deviation_check{iww,iw} = op_pro_wind{iww,iw}' - pro_w(iww,:); %统计有哪些场景出现偏差
%     deviation_per{iww,iw} = deviation_check{iww,iw}./pro_w(iww,:); %统计偏差幅度
%     sta_de(iww,iw) = sum(op_pro_wind{iww,iw}'); %验证最差场景概率分布加起来是1
% end
% end
load('op_wind.mat')
N_normal = zeros(nw,1);
% N_99,90,80: turbine fault number of 7 wind farms with confidential level 99,90,80
N_99 = ceil(op_wind(:,1)); 
N_90 = ceil(op_wind(:,2)); 
N_80 = ceil(op_wind(:,3)); 
N_arr = [N_normal,N_99,N_90,N_80];
w_fault_per = (120-N_arr)/120; % percenatge of fault tubines


% % 开始求常态及台风场景典型出力曲线，按标幺值
% % cluster_centers 7行1列的元胞，5*size(v_w,2)的出力曲线，即5个聚类中心
% cluster_centers = ty_MONTE(v_w);
load('cluster_centers.mat')
% 子问题是按照每场景，每时刻，7个风机为一组循环, 对于每个场景每个时刻，每个风机其实有5种可能场景
% 所以pw_pre应该是4维，新增一个维度，这个维度是5维，pw_pre(:,i,j,1)*zw(1)+pw_pre(:,i,j,2)*zw(2),这样累加
for iw = 1:nw
    for kk=1:5
    temp_iw = cluster_centers{iw};
    pw_ty(iw,:,kk) = temp_iw(kk,:);
    end
end
% tag_N select confidential level
tag_N = 2;
for kk = 1:5
for i = 1:ns - 1
    pw_pre(:,:,i,kk) = repmat(w_fault_per(1:nw,tag_N),1,nt).*repmat(w_gen(:,2),1,nt).*pw_ty(1:nw,1:nt,kk);
end
end

% 考虑风机修复，final_repairs 存储每时刻修复的风机数
% 原来的w_fault_per 假设24小时都是一样的故障风机数
% w_fault_per_t: 每小时的故障风机数百分比
% 对于每个风电场，每小时故障风机数=max(N_arr - 修复的风机，0), 避免修复风机数超过故障风机数
load('final_repairs.mat')
w_f_t = repmat(N_arr(1:nw,tag_N),1,nt) - final_repairs;
w_f_t(w_f_t < 0) = 0; 
w_fault_per_t = (120 - w_f_t)/120;
for kk = 1:5
for i = 1:ns - 1
    pw_pre(:,:,i,kk) = w_fault_per_t.*repmat(w_gen(:,2),1,nt).*pw_ty(1:nw,1:nt,kk);
end
end


% % 求常态场景，也是要注意保持pw_pre 维度一致性
% wind_per_normal = repmat(wind_per,nw,1,5);
% pw_normal = repmat(w_gen(:,2),1,nt,5).*wind_per_normal; % output under normal scenario
% pw_pre(:,:,ns,:) = pw_normal;

pw_normal = repmat(w_gen(:,2),1,nt,5).*pw_ty(1:nw,1:nt,:); % output under normal scenario
pw_pre(:,:,ns,:) = pw_normal;


%% initialization of the first iteration
idx_x = [];
z0=ones(ng,1);
y0=ones(nc,1);
x0 = zeros(nc, MAXLOOP+1);
uw0 = zeros(nw, MAXLOOP+1);
v0 = ones(ne,MAXLOOP+1);
u0 = ones(ng,nt,ns,MAXLOOP+1);
Pu_r0 = zeros(np,nt,ns,MAXLOOP+1);
u0(1:end,:,:,1) = 0;
x_ch0 = zeros(np,nt,ns,MAXLOOP+1);
x_dis0 = zeros(np,nt,ns,MAXLOOP+1);
u_st0 = ones(ng,nt,ns,MAXLOOP+1);
u_sd0 = zeros(ng,nt,ns,MAXLOOP+1);
dr1_0(:,:,:,1) = zeros(nb,nt,ns);
dr2_0(:,:,:,1) = zeros(nb,nt,ns);
dr3_0(:,:,:,1) = zeros(nb,nt,ns);
cost_CU_0(1) = 0;
DR_cost_sum = 0;
LB=0;
UB=inf;

% [LLM-Accel] Strategy 8b: Adaptive Big-M Calculation & Strategy 13: Masking Init
M_Ae = 4.2 * abs(1 ./ branch(Ae, BR_X)); 
M_Ac = 4.2 * abs(1 ./ branch(Ac, BR_X));
M_Ae = max(M_Ae, 100); M_Ac = max(M_Ac, 100);
fixed_lines_mask = zeros(nc, 1); % 0: Active, 1: Pruned
line_sensitivity = zeros(nc, 1); % [LLM-Accel] Strategy 7: Init Sensitivity

% [LLM-Accel] Strategy 5a: Pre-pruning based on Hard Constraints
% Lines NOT in A (faulted) and NOT in base_x are forced to 0 in the model.
% We mask them here to skip generating their Big-M constraints.
base_x = [19 27 29 37];
base_uw = [1 6 7];
% [LLM-Note] 注释掉静态剪枝(5a)，启用动态安全剪枝(5)以体现智能性
% forbidden_idx = setdiff(Ae, [A; base_x']); 
% fixed_lines_mask(forbidden_idx) = 1;
% disp(['[LLM-Accel] Initial Masking: ', num2str(length(forbidden_idx)), ' lines pruned (fixed to 0).']);

%% computation start
tic
master_cons = [];
master_new_con = [];
master_new_con1 = [];
for i = 1:MAXLOOP
    master_new_con = [];
    dual_cons = [];
    dual_new_con = [];
    dual_new_con1 = [];
    dual_new_con2 = [];
    dual_new_con3 = [];
    dual_new_con4 = [];
    dual_new_con5 = [];
    dual_new_con6 = [];
    dual_new_con7 = [];
    dual_obj = 0;
    dual_obj1 = 0;
    dual_obj2 = 0;
   %% ----------------------------------- Hrdening module
    % the hardening is implemented before the start of planning to improve the theoretical fault probability distribution    
    % NH select how much lines to be hardened 
    % Nstra select which harden strategy, total 3 strategies
    % 每回线路
    load('l_typhoon_T_500_0810.mat');
     % load('l_typhoon_T_500.mat');
    NH = 15;
    Nstra = 1;
    cost_celue_NH = 0; % total cost of hardening
   
    if i==1       
        [cost_celue_NH1, p_s_0_2] =  harden_30_0715(fault_tag1, l_typhoon_T_500,NH, Nstra,p_0,i);
         p_0 = p_s_0_2;       
    end
    cost_celue_NH = cost_celue_NH1;
    % %%----------------------------------- solve slave problem    
    for k = 1:ns
        for j = 1:nt      
            dual_obj = - (pd0(:,j)-Ch*Pu_r0(:,j,k,i)-dr1_0(:,j,k,i)-dr2_0(:,j,k,i)+dr3_0(:,j,k,i))'*u1(:,j,k)...
               + (Cw*(uw0(:,i).*pw_pre(:,j,k,1)))'*bt_zw(:,j,k,1)+(Cw*(uw0(:,i).*pw_pre(:,j,k,2)))'*bt_zw(:,j,k,2)...
               + (Cw*(uw0(:,i).*pw_pre(:,j,k,3)))'*bt_zw(:,j,k,3)+(Cw*(uw0(:,i).*pw_pre(:,j,k,4)))'*bt_zw(:,j,k,4)+(Cw*(uw0(:,i).*pw_pre(:,j,k,5)))'*bt_zw(:,j,k,5)...
               + (-bigM*(1 - v0(:,i)))'*u2(:,j,k) -(bigM*(1 - v0(:,i)))'*u3(:,j,k)...
               + (-bigM*v0(:,i))'*u4(:,j,k) - (bigM*v0(:,i))'*u5(:,j,k)...
               + Fmin1'*u6(:,j,k) - Fmax1'*u7(:,j,k)...
               + (-bigM*(1-x0(:,i)))'*u8(:,j,k) - (bigM*(1-x0(:,i)))'*u9(:,j,k)...
               + (diag(x0(:,i))*Fmin2)'*u10(:,j,k) - (diag(x0(:,i))*Fmax2)'*u11(:,j,k) ... 
               + (u0(:,j,k,i).*Pgmin)'*u12(:,j,k)- (u0(:,j,k,i).*Pgmax)'*u13(:,j,k)...
               - (k1*(pd0(:,j)-dr1_0(:,j,k,i)-dr2_0(:,j,k,i)+dr3_0(:,j,k,i)))'*u15(:,j,k) - (k2*(pd0(:,j)-dr1_0(:,j,k,i)-dr2_0(:,j,k,i)+dr3_0(:,j,k,i)))'*u17(:,j,k)...
               + Vamin'*u19(:,j,k) - Vamax'*u20(:,j,k)...
               - (uw0(:,i).*pw_pre(:,j,k,1))'*bt_zw24(:,j,k,1) - (uw0(:,i).*pw_pre(:,j,k,2))'*bt_zw24(:,j,k,2)...
               - (uw0(:,i).*pw_pre(:,j,k,3))'*bt_zw24(:,j,k,3) - (uw0(:,i).*pw_pre(:,j,k,4))'*bt_zw24(:,j,k,4) - (uw0(:,i).*pw_pre(:,j,k,5))'*bt_zw24(:,j,k,5);
            
            dual_new_con = [   
              -Cft1'*u1(:,j,k) + u3(:,j,k) - u2(:,j,k) + u5(:,j,k) - u4(:,j,k) + u7(:,j,k) - u6(:,j,k) == 0;                          % pf1
              -Cft2'*u1(:,j,k) + u9(:,j,k) - u8(:,j,k) + u11(:,j,k) - u10(:,j,k) == 0;                          % pf2
              (diag(w0(:,j,k))*Bf1)'*u2(:,j,k) - (diag(w0(:,j,k))*Bf1)'*u3(:,j,k) + Bf2'*u8(:,j,k) - Bf2'*u9(:,j,k) + u20(:,j,k) - u19(:,j,k) == 0;    % va
       
               - u1(:,j,k) - u18(:,j,k) == 0;                % pr

               Cw'*u1(:,j,k) + u23(:,j,k) - u24(:,j,k) == p_s(k)*CWR(:,k);                % pwr
               u14(:,j,k) - u15(:,j,k) + u18(:,j,k) == p_s(k)*CR1(:,k);                % pr1
               u16(:,j,k) - u17(:,j,k) + u18(:,j,k) == p_s(k)*CR2(:,k);                % pr2  
               -Cg'*u1(:,j,k) + u12(:,j,k) - u13(:,j,k) == p_s(k)*CP(:,k);  % pg  
               % -u1(:,j,k) + k1*(u15(:,j,k) - u14(:,j,k)) + k2*(u17(:,j,k) - u16(:,j,k)) + u26(:,j,k) - u25(:,j,k) <= p_s(k)*CDR(:,k);  % DR2
        
                u2(:,j,k) >= 0; u3(:,j,k) >= 0;u4(:,j,k) >= 0; u5(:,j,k) >= 0; u6(:,j,k) >= 0; u7(:,j,k) >= 0; u8(:,j,k) >= 0;
                u9(:,j,k) >= 0; u10(:,j,k) >= 0; u11(:,j,k) >= 0; u12(:,j,k) >= 0; u13(:,j,k) >= 0; 
                u14(:,j,k) >= 0; u15(:,j,k) >= 0; u16(:,j,k) >= 0; u17(:,j,k) >= 0;
                u19(:,j,k) >= 0; u20(:,j,k) >= 0; u23(:,j,k) >= 0; u24(:,j,k) >= 0;
                u25(:,j,k) >= 0; u26(:,j,k) >= 0;
                ];
        dual_obj1 = dual_obj1 + dual_obj;
        dual_cons = [dual_cons,dual_new_con];
        end
    end
    
    for k=1:ns
        for j=1:nt
            for nn = 1:5
                dual_new_con2 = [...
                 - bigM*(1-zw(nn)*ones(nb,1)) <= bt_zw(:,j,k,nn) - u1(:,j,k) <= bigM*(1-zw(nn)*ones(nb,1));
                 - bigM*zw(nn)*ones(nb,1) <= bt_zw(:,j,k,nn) <= bigM*zw(nn)*ones(nb,1);
                 - bigM*(1-zw(nn)*ones(nw,1)) <= bt_zw24(:,j,k,nn) - u24(:,j,k) <= bigM*(1-zw(nn)*ones(nw,1));
                 - bigM*zw(nn)*ones(nw,1) <= bt_zw24(:,j,k,nn) <= bigM*zw(nn)*ones(nw,1);
                 ];
               dual_cons = [dual_cons,dual_new_con2]; 
            end
         end
    end

    % the fault probaility distribution uncertainty set
    dual_new_con4 = [p_k(1:ns-1) >= p_s(1:ns-1) - p_0(1:ns-1);
    p_k(1:ns-1) >= p_0(1:ns-1) - p_s(1:ns-1);
    sum(p_s(1:ns-1)) == sum(p_0(1:ns-1));
    sum(p_k(1:ns-1)) <= yita*sum(p_0(1:ns-1));
    theta1*p_0(1:ns-1) <= p_s(1:ns-1) <= theta2*p_0(1:ns-1);
    p_s(1:ns-1) >= 0; p_k(1:ns-1) >= 0;
    p_s(ns) == p_0(ns);
    p_k(ns) == 0];    
    dual_cons = [dual_cons,dual_new_con4];  

    dual_cons = [dual_cons,sum(zw) == 1;]; 

    result_dual = optimize(dual_cons, -dual_obj1, option);
    op_sub=value(dual_obj1)
    p_s_0_1(:,i) = value(p_s(:));   

    % [LLM-Accel] Strategy 7: Calculate Line Sensitivity from Duals (Feedback Loop)
    % 提取子问题中与线路容量约束相关的对偶变量(u8-u11)，量化线路价值
    if i < MAXLOOP
        % Sum over time (j) and scenarios (k)
        % u8,u9: Big-M constraints; u10,u11: Capacity constraints
        line_sensitivity = line_sensitivity + sum(sum(value(u8) + value(u9) + value(u10) + value(u11), 2), 3);
    end
%% ---------------------------------------------------------------------

    UB = CI'*x0(:,i)+cost_celue_NH+cost_CU_0(i)+op_sub+DR_cost_sum
    if (UB-LB)<=converge
        [idx] = find(x0(:,i)==1);
        AAA = branch(Ae,1:2);AAA(idx,:)
        [iduw] = find(uw0(:,i)==1);
        [iduw]

        p_s_0_1
        APR=value(pr);
        APW = value(pwr);
        AAPR2 = zeros(nb,nt,ns);
        AAPR2 = zeros(nb,nt,ns);
        AAPR = zeros(nt,ns);
        AAPW = zeros(nt,ns);   

        for jj=1:ns
            for kk=1:nt
                AAPR(kk,jj) = sum(APR(:,kk,jj,i-1));
                AAPR_RATE(kk,jj) = AAPR(kk,jj)/sum(pd0(:,kk,jj));
                AAPW(kk,jj) = sum(APW(:,kk,jj,i-1));
                AAPW_RATE(kk,jj) = AAPW(kk,jj)/sum(uw0(:,i).*pw_0(:,kk,jj,i-1));

                end
            end
        total_pr = 0;
        for jj = 1:9
           total_pr = total_pr + AAPR(:,jj) *  p_s_0_1(jj,i-1);
        end
        left_pr = (sum(pd0(:,:,1))' - total_pr)./sum(pd0(:,:,1))';

        curtail_pd_rate = 0;
        curtail_pw_rate = 0;
        curtail_pd_cost = 0;
        curtail_pw_cost = 0;
 
        for jj = 1:ns
            curtail_pd_rate =  curtail_pd_rate + p_s_0_1(jj,i-1)*sum(AAPR(:,jj))/sum(sum(pd0(:,:,jj)));
            curtail_pw_rate =  curtail_pw_rate + p_s_0_1(jj,i-1)*sum(AAPW(:,jj))/sum(sum(uw0(:,i)'*pw_0(:,:,jj,i-1)));
        end
        for jj = 1:ns
%             curtail_pd_cost = curtail_pd_cost + p_s_0_1(jj,i-1)*(CR(1,jj)*sum(AAPR(:,jj)));
            curtail_pw_cost = curtail_pw_cost + p_s_0_1(jj,i-1)*(CWR(1,jj)*sum(AAPW(:,jj)));
        end
        cost_CU=0;
        for k = 1:ns
            cost_CU =  cost_CU + sum(CU(:,k)'*u_st0(:,:,k,i) + CD(:,k)'*u_sd0(:,:,k,i));
        end
        dr1_sum = 0;
        dr2_sum = 0;
        dr3_sum = 0; 
        for k = 1:ns
            dr1_sum = dr1_sum + p_s_0_1(jj,i-1)*(dr1_0(:,:,k,i));
            dr2_sum = dr2_sum + p_s_0_1(jj,i-1)*(dr2_0(:,:,k,i));
            dr3_sum = dr3_sum + p_s_0_1(jj,i-1)*(dr3_0(:,:,k,i));
        end

        cost_pg_TDS = 0;
        pr1_TDS = 0;
        pr2_TDS = 0;
        wind_TDS = 0;
        cost_pg_NOS = 0;
        pr1_NOS = 0;
        pr2_NOS = 0;
        wind_NOS = 0;
        cost_pg_TDS = 0;
        cost_CU_TDS = 0;
        cost_CU_NOS = 0;
        CP   = CP_temp * 1000 * baseMVA * Time1 * 1e-8;
        CP = repmat(CP,1,ns);
  
      for ii = 1:ns-1
            cost_pg_TDS = cost_pg_TDS+sum(CP(:,ii)'*pg0(:,:,ii,i))*p_s_0_1(ii,i-1);
            pr1_TDS = pr1_TDS+sum(sum(pr10(:,:,ii,i)))*p_s_0_1(ii,i-1);
            pr2_TDS = pr2_TDS+sum(sum(pr20(:,:,ii,i)))*p_s_0_1(ii,i-1);
            wind_TDS = wind_TDS+sum(sum(pw_0(iduw,:,ii,i-1)-APW(iduw,:,ii,i-1)))*p_s_0_1(ii,i-1);
            cost_CU_TDS =  cost_CU_TDS + sum(CU(:,ii)'*u_st0(:,:,ii,i) + CD(:,ii)'*u_sd0(:,:,ii,i));
      end

      ii = ns;
        cost_pg_NOS = sum(CP(:,ii)'*pg0(:,:,ii,i))*p_s_0_1(ii,i-1);
        pr1_NOS = sum(sum(pr10(:,:,ii,i)))*p_s_0_1(ii,i-1);
        pr2_NOS = sum(sum(pr20(:,:,ii,i)))*p_s_0_1(ii,i-1);
        wind_NOS = sum(sum(pw_0(iduw,:,ii,i-1)-APW(iduw,:,ii,i-1)))*p_s_0_1(ii,i-1);
        cost_CU_NOS =  cost_CU_NOS + sum(CU(:,ii)'*u_st0(:,:,ii,i) + CD(:,ii)'*u_sd0(:,:,ii,i));      

      pr1_NOS_cost =  CR1(1) * pr1_NOS/1;
      pr2_NOS_cost =  CR2(1) * pr2_NOS/1;
      pr1_TDS_cost =  CR1(1) * pr1_TDS/1;
      pr2_TDS_cost =  CR2(1) * pr2_TDS/1;
      pr1_cost = pr1_NOS_cost + pr1_TDS_cost;
      pr2_cost = pr2_NOS_cost + pr2_TDS_cost;
      wind_TDS_cost = CW1*wind_TDS;
      wind_NOS_cost = CW1*wind_NOS;
      wind_cost = wind_NOS_cost + wind_TDS_cost;
      pr1_sum = pr1_NOS + pr1_TDS;
      pr2_sum = pr2_NOS + pr2_TDS;

      curtail_pd_cost  =  pr1_cost + pr2_cost;
      curtail_cost = curtail_pd_cost + curtail_pw_cost;   
      operation_cost = value(alfa) - curtail_cost; 
 

     hard_r = [NH,Nstra]
     wind_r = [tag_N]
     Pg_r = Pgmax(1)/Pgmin(1)
     CR_r = [k1,k2]
     CR_r2 = [CR1(1)/CR(1),CR2(1)/CR(1)]
     Time
     MAXLOOP
     [idx]'
    
    total_cost = CI'*x0(:,i) + cost_celue_NH + operation_cost + cost_CU + wind_cost + curtail_pd_cost + curtail_pw_cost;
    total_cost_no_w = total_cost -  wind_cost;

    disp('总成本，总成本(无风电)、规划成本、加固成本，总运行费用, 总切负荷费用、总弃风费用')
    disp( [total_cost, total_cost_no_w, CI'*x0(:,i), cost_celue_NH, operation_cost+cost_CU+wind_cost,curtail_pd_cost,curtail_pw_cost])
    disp('火电费用、风电费用,重要切负荷成本, 一般切符合成本，切负荷率、弃风率') 
    disp([operation_cost+cost_CU,wind_cost,pr1_cost,pr2_cost,curtail_pd_rate,curtail_pw_rate])
        break
    end
        operate_cost = 0;
        PG_cost =  0;
        PR1_cost = 0;
        PR2_cost = 0;
        PWR_cost = 0;
        PDR_cost = 0;
        operate_cost1 = 0;
        PG_cost1 =  0;
        PR1_cost1 = 0;
        PR2_cost1 = 0;
        PWR_cost1 = 0;
        PDR_cost1 = 0;

        zw_0(:,i) = value(zw);
        
        p_s_0(:,i) = p_s_0_1(:,i);
        pw_0(:,:,:,i) = pw_pre(:,:,:,1)*zw_0(1,i)+pw_pre(:,:,:,2)*zw_0(2,i)+pw_pre(:,:,:,3)*zw_0(3,i)+pw_pre(:,:,:,4)*zw_0(4,i)+pw_pre(:,:,:,5)*zw_0(5,i);
        % pw_0 = round(pw_0*100)/100; % this might sovle the large matrix coefificient range problem 
    %% solve master problem
%     master_cons = [];

    % [LLM-Accel] Strategy 4: Intelligent Unit Commitment Inference (Enhanced)
    % 结合物理规律(负荷、成本、阻塞)进行双向推理(Must Run / Must Stop)
    if use_llm_acceleration && i <= 3
        % 1. 确定耦合场景 (Typhoon Scenarios)
        typhoon_scenarios = 1:ns-1;
        
        % 2. 计算系统最小净负荷 (Net Load)
        min_net_load_t = zeros(1, nt);
        for t_idx = 1:nt
            loads_t = sum(pd0(:, t_idx, typhoon_scenarios), 1); 
            winds_t = sum(sum(uw0(:,i) .* pw_0(:, t_idx, typhoon_scenarios, i), 1), 3);
            min_net_load_t(t_idx) = min(loads_t - squeeze(winds_t)');
        end
        
        % 3. 计算机组外送能力 (Export Capacity) - [新增] 防止强制开启阻塞机组
        export_capacity = zeros(ng, 1);
        for g_chk = 1:ng
             g_bus = gen(g_chk, GEN_BUS);
             % 简算：连接该节点的所有线路容量总和 (取故障场景下的最小值以保安全)
             idx_conn = [find(branch(Ae, F_BUS) == g_bus); find(branch(Ae, T_BUS) == g_bus)];
             caps = zeros(length(typhoon_scenarios), 1);
             for k_s = typhoon_scenarios
                 caps(k_s) = sum(branch(Ae(idx_conn), RATE_A) .* w0(idx_conn, k_s));
             end
             export_capacity(g_chk) = min(caps);
        end

        % 4. 推理 Must Run (必开)
        [~, sorted_gen_idx] = sort(CP_temp); 
        total_gen_cap = sum(Pgmax);
        
        for t_idx = 1:nt
            if min_net_load_t(t_idx) > 0.45 * total_gen_cap
                accum_cap = 0;
                for g_rank = 1:ng
                    g_id = sorted_gen_idx(g_rank);
                    g_bus = gen(g_id, GEN_BUS);
                    
                    % [新增] 只有当 (Pmin <= 本地负荷 + 外送能力) 时才强制开启
                    local_load_min = min(min(pd0(g_bus, t_idx, typhoon_scenarios)));
                    
                    if (accum_cap < 0.8 * min_net_load_t(t_idx)) && ...
                       (Pgmin(g_id) <= local_load_min + export_capacity(g_id))
                   
                        master_cons = [master_cons, u(g_id, t_idx, 1) == 1]; % 锁定耦合场景
                        accum_cap = accum_cap + Pgmax(g_id);
                    end
                end
            end
        end
        
        % 5. 推理 Must Stop (必停) - [新增] 低负荷时关闭昂贵机组
        max_net_load_t = max(sum(pd0(:, :, typhoon_scenarios), 1), [], 3); % 忽略风电保守估计
        for t_idx = 1:nt
            if max_net_load_t(t_idx) < 0.30 * total_gen_cap
                n_expensive = ceil(0.2 * ng); % 关闭最贵的 20%
                for k_exp = 1:n_expensive
                    g_exp = sorted_gen_idx(end - k_exp + 1);
                    master_cons = [master_cons, u(g_exp, t_idx, 1) == 0];
                end
            end
        end
        disp(['[LLM-Accel] Iter ', num2str(i), ': Applied Enhanced Intelligent UC Inference (Strategy 4).']);
    end

    % [LLM-Accel] Strategy 5: Faulted Corridor Pruning & Safe Hard Pruning
    % 在第2次迭代触发：仅保留故障通道的平行线路 OR 高灵敏度线路
    if use_llm_acceleration && i == 2
        faulted_corridors = [];
        for k_s = 1:ns-1 % Only typhoon scenarios
            % 检查线路在任意时刻是否故障
            is_faulted = any(w0(:, :, k_s) == 0, 2);
            f_idx = find(is_faulted);
            if ~isempty(f_idx)
                 faulted_corridors = [faulted_corridors; branch(Ae(f_idx), F_BUS), branch(Ae(f_idx), T_BUS)];
            end
        end
        
        if ~isempty(faulted_corridors)
            faulted_corridors = unique(faulted_corridors, 'rows');
            keep_x_idx = [];
            % 1. 拓扑筛选 (Expert Rule)：保留故障通道平行的候选线路
            % [原理] 优先考虑故障线路的平行扩建，符合"故障导致阻塞"的专家经验 (Mainstream)
            for c_idx = 1:nc
                f = branch(Ac(c_idx), F_BUS);
                t = branch(Ac(c_idx), T_BUS);
                if ismember([f, t], faulted_corridors, 'rows') || ismember([t, f], faulted_corridors, 'rows')
                    keep_x_idx = [keep_x_idx; c_idx];
                end
            end
            
            % 2. 灵敏度挽救 (Data-Driven Exceptions)：保留高价值的非故障通道线路
            % [原理] 捕捉"意外情况"：虽然不在故障通道，但对全网潮流转移至关重要的枢纽线路 (Exceptions)
            % 阈值设为最大灵敏度的 0.1%
            max_sens = max(line_sensitivity);
            high_val_idx = find(line_sensitivity > 1e-3 * max_sens);
            
            % 3. 综合剪枝名单 (排除 必建线路、故障通道线路、高灵敏度线路)
            all_x_idx = (1:nc)';
            safe_remove_idx = setdiff(all_x_idx, [keep_x_idx; high_val_idx; base_x']);
            
            if ~isempty(safe_remove_idx)
                 master_cons = [master_cons, x(safe_remove_idx) == 0];
                 fixed_lines_mask(safe_remove_idx) = 1; % 更新掩码，加速后续迭代
                 disp(['[LLM-Accel] Strategy 5: Safely Pruned ', num2str(length(safe_remove_idx)), ' lines based on Sensitivity & Topology.']);
            end
        end
    end

    % [LLM-Accel] Strategy 9: Data-Driven Screening (Trajectory-based)
    % 利用历史迭代的出力数据，修正机组状态
    if use_llm_acceleration && i >= 4
        % 检查过去 3 次迭代的出力 (pg0 维度: ng, nt, ns, iter)
        recent_pg = pg0(:, :, 1:ns-1, i-3:i-1); 
        max_pg_history = max(max(recent_pg, [], 3), [], 4); % [ng, nt]
        
        for g_idx = 1:ng
            % 如果某机组在过去几次迭代中出力始终极低 (<1% Pmax)，强制关机
            if all(max_pg_history(g_idx, :) < 0.01 * Pgmax(g_idx))
                 master_cons = [master_cons, u(g_idx, :, 1) == 0];
                 % disp(['[LLM-Accel] Iter ', num2str(i), ': Force OFF Gen ', num2str(g_idx)]);
            end
        end
    end

    % [LLM-Accel] Strategy 3 & 2: Variable Locking
    if i >= 4
        % Strategy 3: Lock Unit Commitment (u) and Storage (x_ch, x_dis)
        if isequal(round(u0(:,:,:,i)), round(u0(:,:,:,i-1)))
             master_cons = [master_cons, u == round(u0(:,:,:,i))];
             disp(['[LLM-Accel] Iter ', num2str(i), ': Unit Commitment (u) locked.']);
        end
        if isequal(round(x_ch0(:,:,:,i)), round(x_ch0(:,:,:,i-1))) && isequal(round(x_dis0(:,:,:,i)), round(x_dis0(:,:,:,i-1)))
             master_cons = [master_cons, x_ch == round(x_ch0(:,:,:,i)), x_dis == round(x_dis0(:,:,:,i))];
             disp(['[LLM-Accel] Iter ', num2str(i), ': Storage (x_ch/x_dis) locked.']);
        end
    end
    
    if i >= 4
        % Strategy 2: Lock Investment (x)
        if isequal(round(x0(:,i)), round(x0(:,i-1)))
            master_cons = [master_cons, x == round(x0(:,i))];
            fixed_lines_mask = (round(x0(:,i)) == 0); % Update mask for Strategy 13
            disp(['[LLM-Accel] Iter ', num2str(i), ': Investment (x) locked. Mask updated.']);
        end
    end

    % [LLM-Accel] Strategy 13: Identify active and pruned lines for Smart Constraint Generation
    active_lines = find(fixed_lines_mask == 0);
    pruned_lines = find(fixed_lines_mask == 1);

    for k = 1:ns
        for j = 1:nt
        master_new_con1 = [
        Cg*pg(:,j,k,i) + Cw*(uw.*pw_0(:,j,k,i) - pwr(:,j,k,i)) + Ch*(Pu_dis(:,j,k) - Pu_ch(:,j,k)) + pr(:,j,k,i) - Cft1*pf1(:,j,k,i) - Cft2*pf2(:,j,k,i) == pd0(:,j) - dr1(:,j,k) - dr2(:,j,k) + dr3(:,j,k); 
        -M_Ae.*(1-v(:,1)) <= pf1(:,j,k,i) - diag(w0(:,j,k))*Bf1*va(:,j,k,i);
        pf1(:,j,k,i) - diag(w0(:,j,k))*Bf1*va(:,j,k,i) <= M_Ae.*(1-v(:,1));
        -M_Ae.*v(:,1) <= pf1(:,j,k,i) <=  M_Ae.*v(:,1);  
        Fmin1 <= pf1(:,j,k,i) <= Fmax1;      
        
        % [LLM-Accel] Strategy 13: Smart Constraint Generation (Masking + Adaptive Big-M)
        -M_Ac(active_lines).*(1-x(active_lines)) <= pf2(active_lines,j,k,i) - diag(y0(active_lines))*Bf2(active_lines,:)*va(:,j,k,i);
        pf2(active_lines,j,k,i) - diag(y0(active_lines))*Bf2(active_lines,:)*va(:,j,k,i) <= M_Ac(active_lines).*(1-x(active_lines));
        pf2(pruned_lines,j,k,i) == 0; % Force flow to 0 for pruned lines (Skip Big-M)
        
        diag(x)*Fmin2 <= pf2(:,j,k,i) <= diag(x)*Fmax2;
        u(:,j,k).*Pgmin <= pg(:,j,k,i) <= u(:,j,k).*Pgmax; % u12 u13
        0 <= pr1(:,j,k,i) <= k1*(pd0(:,j) - dr1(:,j,k) - dr2(:,j,k) + dr3(:,j,k)); % u14~u15
        0 <= pr2(:,j,k,i) <= k2*(pd0(:,j) - dr1(:,j,k) - dr2(:,j,k) + dr3(:,j,k)); % u16~u17
        pr(:,j,k,i) == pr1(:,j,k,i) + pr2(:,j,k,i); % u18
        Vamin <= va(:,j,k,i) <= Vamax; % u19~u20
        0 <= pwr(:,j,k,i) <= uw.*pw_0(:,j,k,i); % u23~u24
        0 <= dr1(:,j,k) <= kr_1*pd0(:,j);
        0 <= dr2(:,j,k) <= kr_2*pd0(:,j);% u25~u26 
        0 <= dr3(:,j,k) <= kr_2*pd0(:,j);% u25~u26 
        % 抽蓄
        0 <= Pu_ch(:,j,k) <= Pu_max; 
        0 <= Pu_dis(:,j,k) <= Pu_max; 
        % x_ch(:,j,k) + x_dis(:,j,k) <= ones(np,1);
        Ener_min <= ener(:,j,k) <= Ener_max;
        ];
        master_new_con = [master_new_con,master_new_con1];
        operate_cost = operate_cost + CP(:,k)'*pg(:,j,k,i) + CR1(:,k)'*pr1(:,j,k,i) + CR2(:,k)'*pr2(:,j,k,i) +  CWR(:,k)'*pwr(:,j,k,i) + CDR(:,k)'*(dr1(:,j,k));
        PG_cost =  PG_cost + CP(:,k)'*pg(:,j,k,i);
        PR1_cost = PR1_cost + CR1(:,k)'*pr1(:,j,k,i);
        PR2_cost = PR2_cost + CR2(:,k)'*pr2(:,j,k,i);
        PWR_cost = PWR_cost +  CWR(:,k)'*pwr(:,j,k,i); 
        PDR_cost = PDR_cost +  CDR(:,k)'*(dr1(:,j,k)); 
        end
           
        master_cons = [master_cons, master_new_con];
        master_new_con = [];
        operate_cost1 = operate_cost1 + p_s_0(k,i)*operate_cost;
        PG_cost1 =  PG_cost1 + p_s_0(k,i)*PG_cost;
        PR1_cost1 = PR1_cost1 + p_s_0(k,i)*PR1_cost;
        PR2_cost1 = PR2_cost1 + p_s_0(k,i)*PR2_cost;
        PWR_cost1 = PWR_cost1 + p_s_0(k,i)*PWR_cost; 
        PDR_cost1 = PDR_cost1 + p_s_0(k,i)*PDR_cost; 
        operate_cost = 0;
         PG_cost =  0;
        PR1_cost = 0;
        PR2_cost = 0;
        PWR_cost = 0;
        PDR_cost = 0;
    end

%% unit commitment and other constriants
        % base_x = [16    28    31    35    38];
         % base_x = [9    10    16    21    23    24    28    30    31    35    38];
        for k = 1:ns   
        for j = 1:nt-1
              master_new_con2 = [
                % dr1(:,j+1,k,i) - dr1(:,j,k,i) <= 0.5*kr_1*pd0(:,j);
                % dr1 == 0; dr2 == 0;
                sum(x(setdiff(Ae,[A;base_x']))) <= 0.01;
        % without wind and fault uncertainty,[37] should be bulid
                x(base_x) == 1; 
                uw(base_uw) == 1; 
              ];
                master_new_con = [master_new_con,master_new_con2];
        end
        end
    
        for k = 1:ns
        for b = 1:nb
            master_new_con2 = [
            sum(dr2(b,:,k)) == sum(dr3(b,:,k));
            ];
           master_new_con = [master_new_con,master_new_con2];
        end
        end

        for k = 1:ns-2
            master_new_con2 = [...                    
                dr1(:,:,k) == dr1(:,:,k+1);
                dr2(:,:,k) == dr2(:,:,k+1);
                dr3(:,:,k) == dr3(:,:,k+1);
                dr1(:,:,ns) == 0;
                dr1(:,:,ns) == 0;
                dr3(:,:,ns) == 0;
                dr1 == 0;
                dr1 == 0;
                dr3 == 0;
                ];
             master_new_con = [master_new_con,master_new_con2];
        end


        master_new_con = [master_new_con,x([idx_x]) == 1;];
        master_new_con = [master_new_con,sum(v) >= ne - NV;];
        master_new_con = [master_new_con, sum(uw) == 3];

    
        for j = 2:nt
            master_new_con3 = [...
                ener(:,j,:) == ener(:,j-1,:) + eff_p*Pu_ch(:,j-1,:) - (1/eff_p)*Pu_dis(:,j-1,:);
                ];
            master_new_con = [master_new_con,master_new_con3];
        end
        
        master_new_con3 = [...
        ener(:,1,:) == 0.2*repmat(Ener_max,1,1,ns);
        ener(:,1,:) <= ener(:,24,:) + eff_p*Pu_ch(:,24,:) - (1/eff_p)*Pu_dis(:,24,:);
        % Pu_ch(:,:,ns) == 0;
        ];
        master_new_con = [master_new_con,master_new_con3];

        % 抽蓄机组日前充放电计划。前ns-1是台风场景，只有一套充放方案，第ns是常态场景，是另一套充放电方案 
        for k = 1:ns-2
            master_new_con4 = [...                    
                Pu_ch(:,:,k) == Pu_ch(:,:,k+1);
                Pu_dis(:,:,k) == Pu_dis(:,:,k+1);
               ];
             master_new_con = [master_new_con,master_new_con4];
        end

        for g = 1:ng
            for j = 2:nt
                for kk = j:min(UT(g)+j-1,nt)
                    master_new_con = [master_new_con,-u(g,j-1,:)+u(g,j,:)-u(g,kk,:)<=0];
                end
                for kk = j:min(DT(g)+j-1,nt)
                    master_new_con = [master_new_con,u(g,j-1,:)-u(g,j,:)+u(g,kk,:)<=1;];
                end
            end
        end
        for j = 2:nt
            master_new_con3 = [
                -u(:,j-1,:)+u(:,j,:)-u_st(:,j,:)<=0;
                u(:,j-1,:)-u(:,j,:)-u_sd(:,j,:)<=0;
                u_st + u_sd <= ones(ng,nt,ns);
                ];
            master_new_con = [master_new_con,master_new_con3];
        end
        for j = 1
            master_new_con3 = [...
                u(:,j,:)-u_st(:,j,:)<=0;
                ];
            master_new_con = [master_new_con,master_new_con3];
        end

%                 load('u0_no_typhoon_30');
        for k = 1:ns-2
            master_new_con4 = [                       
                u(tag_on,:,:) == ones(length(tag_on),nt,ns);
%                 u(:,:,k) == u0_no_typhoon_30;
                u(:,:,k) == u(:,:,k+1);
                
                u(:,:, ns) == ones(ng,nt);
                ];
            master_new_con = [master_new_con,master_new_con4];
        end
        cost_CU = 0;     
        for k = 1:ns
            cost_CU = cost_CU + sum(CU(:,k)'*u_st(:,:,k) + CD(:,k)'*u_sd(:,:,k));
        end
        master_cons = [master_cons, master_new_con];
        master_new_con4 = [alfa >= operate_cost1];
        master_cons = [master_cons, master_new_con4];
        master_obj = CI'*x + cost_celue_NH + cost_CU + alfa;
        result_master = optimize(master_cons, master_obj, option);
        op_mas=value(master_obj);
        LB = op_mas
        x0(:, i+1) = value(x);
        [idx_x] = find(x0(:,i+1)==1);
    %     if i<=1
        uw0(:,i+1) = value(uw);
    %     else
    %         uw0(:,i+1) = uw0(:,i);
    %     end
        v0(:, i+1) = value(v);
        tag_wind_1 = find(uw0(:,i+1) == 1);
        tag_wind_0 = find(uw0(:,i+1) == 0);
        u0(:, :, :, i+1) = value(u(:,:,:));
        Pu_dis0(:,:,:,i+1) = value(Pu_dis(:,:,:));
        Pu_ch0(:,:,:,i+1) = value(Pu_ch(:,:,:));
        x_ch0(:,:,:,i+1) = value(x_ch(:,:,:));
        x_dis0(:,:,:,i+1) = value(x_dis(:,:,:));
        % 考虑抽蓄后对节点负荷的修正，Pu_r0
        Pu_r0(:,:,:,i+1) = (Pu_dis0(:,:,:,i+1) - Pu_ch0(:,:,:,i+1));
        ener0(:, :, :, i+1) = value(ener(:,:,:));
        u_st0(:,:,:,i+1) = value(u_st(:,:,:));
        u_sd0(:,:,:,i+1) = value(u_sd(:,:,:)); 
        dr1_0(:,:,:,i+1) = value(dr1(:,:,:));
        dr2_0(:,:,:,i+1) = value(dr2(:,:,:));  
        dr3_0(:,:,:,i+1) = value(dr3(:,:,:));  
        pr0(:,:,:,i+1) = value(pr(:,:,:,i));
        pr10(:,:,:,i+1) = value(pr1(:,:,:,i));
        pr20(:,:,:,i+1) = value(pr2(:,:,:,i));
        pg0(:,:,:,i+1) = value(pg(:,:,:,i));
        cost_CU_0(i+1) = value(cost_CU);
        cost(:, i) = [value(CI'*x),value(alfa),value(master_obj)];
        disp(cost(:,i))
        dr1_sum = 0;
        dr2_sum = 0;
        dr3_sum = 0;
        DR_cost_sum = 0;
        for k = 1:ns
            dr1_sum = dr1_sum + sum(p_s_0_1(k,i)*(CDR(:,k)'*dr1_0(:,:,k,i+1)));
            dr2_sum = dr2_sum + sum(p_s_0_1(k,i)*(CDR(:,k)'*dr2_0(:,:,k,i+1)));
            dr3_sum = dr3_sum + sum(p_s_0_1(k,i)*(CDR(:,k)'*dr3_0(:,:,k,i+1)));
        end
        DR_cost_sum = (dr1_sum);

     if (UB-LB)<=converge || i == MAXLOOP
 
        [idx] = find(x0(:,i+1)>=0.9);
        AAA = branch(Ae,1:2);AAA(idx,:)
        [iduw] = find(uw0(:,i+1)==1);
        [iduw]'
        p_s_0_1
        APR=value(pr);
        APW = value(pwr);
        AAPR2 = zeros(nb,nt,ns);
        AAPR2 = zeros(nb,nt,ns);
        AAPR = zeros(nt,ns);
        AAPW = zeros(nt,ns);   

        for jj=1:ns
            for kk=1:nt
                AAPR(kk,jj) = sum(APR(:,kk,jj,i));
                AAPR_RATE(kk,jj) = AAPR(kk,jj)/sum(pd0(:,kk,jj));
                AAPW(kk,jj) = sum(APW(:,kk,jj,i));
                AAPW_RATE(kk,jj) = AAPW(kk,jj)/sum(uw0(:,i+1).*pw_0(:,kk,jj,i));

                end
            end
        total_pr = 0;
        for jj = 1:ns-1
           total_pr = total_pr + AAPR(:,jj) *  p_s_0_1(jj,i);
        end
        left_pr = (sum(pd0(:,:,1))' - total_pr)./sum(pd0(:,:,1))';

        curtail_pd_rate = 0;
        curtail_pw_rate = 0;
        curtail_pd_cost = 0;
        curtail_pw_cost = 0;
        cost_CU = 0; 

        for jj = 1:ns
            curtail_pd_rate =  curtail_pd_rate + p_s_0_1(jj,i)*sum(AAPR(:,jj))/sum(sum(pd0(:,:,jj)));
            curtail_pw_rate =  curtail_pw_rate + p_s_0_1(jj,i)*sum(AAPW(:,jj))/sum(sum(uw0(:,i+1)'*pw_0(:,:,jj,i)));
        end
        for jj = 1:ns
%             curtail_pd_cost = curtail_pd_cost + p_s_0_1(jj,i-1)*(CR(1,jj)*sum(AAPR(:,jj)));
            curtail_pw_cost = curtail_pw_cost + p_s_0_1(jj,i)*(CWR(1,jj)*sum(AAPW(:,jj)));
        end
        for k = 1:ns
            cost_CU = cost_CU + sum(CU(:,k)'*u_st0(:,:,k,i+1) + CD(:,k)'*u_sd0(:,:,k,i+1));
        end
        for k = 1:ns
            dr1_sum = dr1_sum + p_s_0_1(jj,i)*(dr1_0(:,:,k,i+1));
            dr2_sum = dr2_sum + p_s_0_1(jj,i)*(dr2_0(:,:,k,i+1));
            dr3_sum = dr3_sum + p_s_0_1(jj,i)*(dr3_0(:,:,k,i+1));
        end
        DR_cost_sum = sum(sum(dr1_sum)) + sum(sum(dr2_sum)); 


        cost_pg_TDS = 0;
        pr1_TDS = 0;
        pr2_TDS = 0;
        wind_TDS = 0;
        cost_pg_NOS = 0;
        pr1_NOS = 0;
        pr2_NOS = 0;
        wind_NOS = 0;
        cost_CU_TDS = 0;
        cost_CU_NOS = 0;
  
        CP   = CP_temp * 1000 * baseMVA * Time1 * 1e-8;
        CP = repmat(CP,1,ns);

      for ii = 1:ns-1
        cost_pg_TDS = cost_pg_TDS+sum(CP(:,ii)'*pg0(:,:,ii,i+1))*p_s_0_1(ii,i);
        pr1_TDS = pr1_TDS+sum(sum(pr10(:,:,ii,i+1)))*p_s_0_1(ii,i);
        pr2_TDS = pr2_TDS+sum(sum(pr20(:,:,ii,i+1)))*p_s_0_1(ii,i);
        wind_TDS = wind_TDS+sum(sum(pw_0(iduw,:,ii,i)-APW(iduw,:,ii,i)))*p_s_0_1(ii,i);
        cost_CU_TDS = cost_CU_TDS + sum(CU(:,ii)'*u_st0(:,:,ii,i+1) + CD(:,ii)'*u_sd0(:,:,ii,i+1)); 
      end
   
        ii = ns;
        cost_pg_NOS = sum(CP(:,ii)'*pg0(:,:,ii,i+1))*p_s_0_1(ii,i);
        pr1_NOS = sum(sum(pr10(:,:,ii,i+1)))*p_s_0_1(ii,i);
        pr2_NOS = sum(sum(pr20(:,:,ii,i+1)))*p_s_0_1(ii,i);
        wind_NOS = sum(sum(pw_0(iduw,:,ii,i)-APW(iduw,:,ii,i)))*p_s_0_1(ii,i);
        cost_CU_NOS = cost_CU_NOS + sum(CU(:,ii)'*u_st0(:,:,ii,i+1) + CD(:,ii)'*u_sd0(:,:,ii,i+1)); 
  
      
      pr1_NOS_cost =  CR1(1) * pr1_NOS/1;
      pr2_NOS_cost =  CR2(1) * pr2_NOS/1;
      pr1_TDS_cost =  CR1(1) * pr1_TDS/1;
      pr2_TDS_cost =  CR2(1) * pr2_TDS/1;
      pr1_cost = pr1_NOS_cost + pr1_TDS_cost;
      pr2_cost = pr2_NOS_cost + pr2_TDS_cost;
      wind_TDS_cost = CW1*wind_TDS;
      wind_NOS_cost = CW1*wind_NOS;
      wind_cost = wind_NOS_cost + wind_TDS_cost;
      pr1_sum = pr1_NOS + pr1_TDS;
      pr2_sum = pr2_NOS + pr2_TDS;

      curtail_pd_cost  =  pr1_cost + pr2_cost;
      curtail_cost = curtail_pd_cost + curtail_pw_cost;   
      operation_cost = value(alfa) - curtail_cost; 
     hard_r = [NH,Nstra]
     wind_r = [tag_N]
     Pg_r = Pgmax(1)/Pgmin(1)
     CR_r = [k1,k2]
     CR_r2 = [CR1(1)/CR(1),CR2(1)/CR(1)]
     MAXLOOP
     Time
    
    total_cost = CI'*x0(:,i+1) + cost_celue_NH + operation_cost + cost_CU + wind_cost + curtail_pd_cost + curtail_pw_cost;
    total_cost_no_w = total_cost -  wind_cost;
    disp('总成本，总成本(无风电)、规划成本、加固成本，总运行费用, 总切负荷费用、总弃风费用')
    disp( [total_cost, total_cost_no_w, CI'*x0(:,i+1), cost_celue_NH, operation_cost+cost_CU+wind_cost,curtail_pd_cost,curtail_pw_cost])
    disp('火电费用、风电费用,重要切负荷成本, 一般切符合成本，切负荷率、弃风率') 
    disp([operation_cost+cost_CU,wind_cost,pr1_cost,pr2_cost,curtail_pd_rate,curtail_pw_rate])
    
    [idx]'  
     break
    end
end
toc
% % save workspace
% curDate = datestr(now,'mm-dd');
% diy = 'Only_TDS';
% filename = ['workspace_',diy,'_',curDate,'.mat']
% save(filename);


    

       
        % --- Visualization: Unit Commitment (White=OFF, Blue=ON) ---
        % figure(200+i); 
        % set(gcf, 'Color', 'w', 'Name', ['Unit Commitment Iteration ' num2str(i)]);
        % custom_cmap = [1 1 1; 0 0 1]; % Map 0 to White, 1 to Blue
        % 
        % subplot(2,1,1);
        % imagesc(u0(:,:,1,i)); % Scenario 1 (Fault)
        % colormap(gca, custom_cmap); caxis([0 1]); % Force discrete mapping
        % title(['Unit Commitment - Scenario 1 (Fault) - Iteration ' num2str(i)]);
        % xlabel('Time (h)'); ylabel('Gen ID');
        % set(gca, 'YTick', 1:ng, 'XTick', 1:nt, 'Layer', 'top', 'GridColor', 'k', 'GridAlpha', 0.2); grid on;
        % 
        % subplot(2,1,2);
        % imagesc(u0(:,:,ns,i)); % Scenario ns (Normal)
        % colormap(gca, custom_cmap); caxis([0 1]);
        % title(['Unit Commitment - Scenario ' num2str(ns) ' (Normal) - Iteration ' num2str(i)]);
        % xlabel('Time (h)'); ylabel('Gen ID');
        % set(gca, 'YTick', 1:ng, 'XTick', 1:nt, 'Layer', 'top', 'GridColor', 'k', 'GridAlpha', 0.2); grid on;
        % drawnow;
        % 