clear; clc;
define_constants;

%% 1) 读取118节点算例 + 先跑一次潮流（拿到VS的相角）
mpc0 = loadcase('case118');
mpopt = mpoption('verbose', 0, 'out.all', 0);
res0  = runpf(mpc0, mpopt);

if ~res0.success
    error('base case 潮流不收敛，无法获得VS。');
end

%% 2) Ybus
[Ybus, ~, ~] = makeYbus(mpc0.baseMVA, mpc0.bus, mpc0.branch);
Ybus = full(Ybus);

%% 3) 分区：L=PQ节点，S=PV+REF
L = find(res0.bus(:, BUS_TYPE) == PQ);
S = find(res0.bus(:, BUS_TYPE) ~= PQ);
nL = length(L);
YLL = Ybus(L, L);
YLS = Ybus(L, S);

%% 4) S区电压相量 VS（用潮流结果的Vm/Va）
VS = res0.bus(S, VM) .* exp(1j * res0.bus(S, VA) * pi/180);

%% 5) 开路电压 E（L区）
E = -(YLL \ (YLS * VS));

%% 6) 基准负载（p.u.）+ 缩放系数 o
SL0 = (mpc0.bus(L, PD) + 1j*mpc0.bus(L, QD)) / mpc0.baseMVA;   % p.u.
SL0(1:25) = -SL0(1:25);
%% ====== 判据1：4*norm(A,inf) <= 1 -> 找 w1* ======
for w = 1:1e-4:10
    SL = w*SL0;
    A  = diag(1./E) * inv(YLL) * diag(conj(SL)) * diag(1./conj(E));
    p1 = 4*norm(A,'inf');

    if p1 > 1
           w1 = w-1e-4; 
           break;
    end
end

%% ====== 判据2：a+r+2*sqrt(a*r) <= 1 -> 找 w2* ======

for w = 1:1e-4:10
    SL = w*SL0;
    A  = diag(1./E) * inv(YLL) * diag(conj(SL)) * diag(1./conj(E));

    a  = norm(A,'inf');
    r  = norm(sum(A,2),'inf');
    p2 = sqrt(a) + sqrt(r) ;

    if p2 > 1
           w2 = w-1e-4; 
           break;
    end
    end

%% ====== 判据3：a + 3*(r/2)^(2/3) <= 1 -> 找 w3* ======
for w = 1:1e-4:10
    SL = w*SL0;
    A  = diag(1./E) * inv(YLL) * diag(conj(SL)) * diag(1./conj(E));

    a  = norm(A,'inf');
    r  = norm(sum(A,2),'inf');
    p3 = a + 3*(r/2)^(2/3);

    if p3 > 1
           w3 = w-1e-4; 
           break;
    end
    end

fprintf('w1*=%.4f\nw2*=%.4f\nw3*=%.4f\n', w1, w2, w3);
%% ===== 用不动点法从 w3 开始找真实负载边界（保留四位小数）=====
for w = w3:1e-4:10 
    SL = w*SL0;
    A  = diag(1./E) * inv(YLL) * diag(conj(SL)) * diag(1./conj(E));
    %不动点迭代法求负载电压
    v=ones(nL ,50);%初值
        for k=1:50 %迭代次数
            v(:,k+1) = ones(nL,1) - A * (1 ./ conj(v(:, k)));
        end
        if max(abs(abs(v(:, 50)) - abs(v(:, 49)))) > 1e-6
           w4 = w - 1e-4;
           break;
        end
end

fprintf('真实负载边界(最后收敛) w_real = %.4f\n', w4);
