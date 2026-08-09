clear;
clc;
close all;

%% =========================================================
%  0. 文件设置
%
%  每个CSV文件共三列：
%  第1列：时间，单位s
%  第2列：电机实际转速，单位r/min
%  第3列：液压缸位移，单位mm
% ==========================================================

fileNames = {
    'extend300.csv'
    'extend400.csv'
    'extend500.csv'
    'extend700.csv'
    'extend900.csv'
};

nominalSpeed = [300; 400; 500; 700; 900];

% 是否将每组位移的初始值调整为0
removeInitialDisplacement = true;

% 最终离散状态空间模型采样周期
Ts_state = 0.001;

groupNumber = numel(fileNames);

%% =========================================================
%  结果存储
% ==========================================================

K_all = zeros(groupNumber, 1);
a_all = zeros(groupNumber, 1);
b_all = zeros(groupNumber, 1);

R2_all   = zeros(groupNumber, 1);
RMSE_all = zeros(groupNumber, 1);
T_all    = zeros(groupNumber, 1);
N_all    = zeros(groupNumber, 1);
rank_all = zeros(groupNumber, 1);

% 保存离散辨识参数
% theta = [d1 d2 d3 f0 f1 f2 f3]'
theta_all = zeros(groupNumber, 7);

% 保存每组连续传递函数
Gc_all = cell(groupNumber, 1);

%% =========================================================
%  五组数据分别辨识
% ==========================================================

for g = 1:groupNumber

    fprintf('\n');
    fprintf('==================================================\n');
    fprintf('第%d组：%s，名义转速为%d r/min\n', ...
        g, fileNames{g}, nominalSpeed(g));
    fprintf('==================================================\n');

    %% =====================================================
    %  读取液压缸时域输入、输出数据
    %
    %  Np(k)：电机转速
    %  Xp(k)：液压缸位移
    % ======================================================

    rawData = readmatrix(fileNames{g});

    if size(rawData, 2) < 3
        error('%s必须至少包含时间、转速、位移三列。', ...
            fileNames{g});
    end

    rawData = rawData(:, 1:3);

    % 删除表头、空行、NaN和Inf数据
    validRows = all(isfinite(rawData), 2);
    rawData = rawData(validRows, :);

    t  = rawData(:, 1);
    Np = rawData(:, 2);
    Xp = rawData(:, 3);

    t  = t(:);
    Np = Np(:);
    Xp = Xp(:);

    if length(t) < 20
        error('%s中的有效数据点过少。', fileNames{g});
    end

    if any(diff(t) <= 0)
        error('%s的时间列必须严格递增。', fileNames{g});
    end

    if removeInitialDisplacement
        Xp = Xp - Xp(1);
    end

    N = length(Xp);
    N_all(g) = N;

    %% =====================================================
    %  式（7），确定双线性变换采样时间T
    %
    %             2   1-z^(-1)
    %       s = ----- ---------
    %             T   1+z^(-1)
    %
    %  采样周期由CSV文件的时间列计算。
    % ======================================================

    deltaT = diff(t);
    T = median(deltaT);

    T_all(g) = T;

    fprintf('数据点数N = %d\n', N);
    fprintf('采样时间T = %.9g s\n', T);

    samplingDeviation = max(abs(deltaT - T));

    if samplingDeviation > 0.01 * T
        warning('%s的采样周期波动超过1%%。', fileNames{g});
    end

    %% =====================================================
    %  式（8），连续传递函数结构
    %
    %                         K
    %       G(s) = ----------------------
    %                a*s^3+b*s^2+s
    %
    %  此处K、a、b均未知，先辨识离散模型。
    % ======================================================

    %% =====================================================
    %  式（9），建立离散传递函数结构
    %
    %             B0+B1*z^-1+B2*z^-2+B3*z^-3
    % H(z) = ---------------------------------------
    %             A0+A1*z^-1+A2*z^-2+A3*z^-3
    %
    % 将分母首项归一化后，写为：
    %
    %             f0+f1*z^-1+f2*z^-2+f3*z^-3
    % H(z) = ---------------------------------------
    %              1+d1*z^-1+d2*z^-2+d3*z^-3
    %
    % 其中：
    %
    % d1=A1/A0，d2=A2/A0，d3=A3/A0
    % f0=B0/A0，f1=B1/A0，f2=B2/A0，f3=B3/A0
    % ======================================================

    %% =====================================================
    %  式（10），建立离散输入-输出方程
    %
    % Xp(k) =
    % -d1*Xp(k-1)
    % -d2*Xp(k-2)
    % -d3*Xp(k-3)
    % +f0*Np(k)
    % +f1*Np(k-1)
    % +f2*Np(k-2)
    % +f3*Np(k-3)
    % ======================================================

    X_vector = Xp(4:N);

    %% =====================================================
    %  式（11），写成矩阵形式
    %
    %                  X = N*theta+e
    %
    % theta =
    % [d1 d2 d3 f0 f1 f2 f3]'
    % ======================================================

    N_matrix = [
        -Xp(3:N-1), ...
        -Xp(2:N-2), ...
        -Xp(1:N-3), ...
         Np(4:N),   ...
         Np(3:N-1), ...
         Np(2:N-2), ...
         Np(1:N-3)
    ];

    currentRank = rank(N_matrix);
    rank_all(g) = currentRank;

    fprintf('回归矩阵秩 = %d/7\n', currentRank);

    if currentRank < 7
        warning(['第%d组回归矩阵不满列秩。固定转速输入可能导致' ...
                 '输入项高度相关，辨识结果需要谨慎检查。'], g);
    end

    %% =====================================================
    %  式（12），定义最小二乘误差指标
    %
    % J = e'*e
    %   = (X-N*theta)'*(X-N*theta)
    % ======================================================

    %% =====================================================
    %  式（13），利用最小二乘法辨识参数
    %
    % theta_hat = inv(N'*N)*N'*X
    %
    % MATLAB中使用反斜杠求解：
    %
    % theta_hat = N_matrix \ X_vector
    %
    % 不直接计算矩阵逆，数值稳定性更好。
    % ======================================================

    theta_hat = N_matrix \ X_vector;

    theta_all(g, :) = theta_hat';

    d1 = theta_hat(1);
    d2 = theta_hat(2);
    d3 = theta_hat(3);

    f0 = theta_hat(4);
    f1 = theta_hat(5);
    f2 = theta_hat(6);
    f3 = theta_hat(7);

    %% =====================================================
    %  根据辨识参数建立离散传递函数H(z)
    %
    %             f0+f1*z^-1+f2*z^-2+f3*z^-3
    % H(z) = ---------------------------------------
    %              1+d1*z^-1+d2*z^-2+d3*z^-3
    % ======================================================

    numeratorDiscrete = [f0, f1, f2, f3];
    denominatorDiscrete = [1, d1, d2, d3];

    Hd = tf( ...
        numeratorDiscrete, ...
        denominatorDiscrete, ...
        T, ...
        'Variable', 'z^-1');

    fprintf('\n辨识得到的离散传递函数H_%d(z)：\n', g);
    disp(Hd);

    %% =====================================================
    %  利用逆双线性变换转换回连续传递函数
    %
    % 对应式（7）的逆过程：
    %
    %       H(z) --d2c,tustin--> Graw(s)
    %
    % 这一处理方式与你之前的代码一致。
    % ======================================================

    Gc_raw = d2c(Hd, 'tustin');

    Gc_all{g} = Gc_raw;

    fprintf('逆双线性变换得到的连续传递函数：\n');
    disp(Gc_raw);



    [numContinuous, denContinuous] = ...
        tfdata(Gc_raw, 'v');

    % 确保连续分母为三阶形式
    if length(denContinuous) < 4
        denContinuous = [
            zeros(1, 4-length(denContinuous)), ...
            denContinuous
        ];
    end

    % 确保连续分子按三阶形式补零
    if length(numContinuous) < 4
        numContinuous = [
            zeros(1, 4-length(numContinuous)), ...
            numContinuous
        ];
    end

    % 分母形式：
    % denContinuous =
    % [q3 q2 q1 q0]
    q1 = denContinuous(end-1);

    if abs(q1) < eps
        error('第%d组连续模型的s项系数接近0，无法归一化。', g);
    end

    numNormalized = numContinuous / q1;
    denNormalized = denContinuous / q1;

    a = denNormalized(1);
    b = denNormalized(2);

    % 连续分子常数项，即低频增益参数K
    K = numNormalized(end);

    K_all(g) = K;
    a_all(g) = a;
    b_all(g) = b;

    % 用提取出的K、a、b重新建立标准传递函数
    G_standard = tf(K, [a, b, 1, 0]);

    fprintf('归一化连续分子系数：\n');
    disp(numNormalized);

    fprintf('归一化连续分母系数：\n');
    disp(denNormalized);

    fprintf('提取结果：\n');
    fprintf('K = %.10g\n', K);
    fprintf('a = %.10g\n', a);
    fprintf('b = %.10g\n', b);

    fprintf('标准形式连续传递函数G_%d(s)：\n', g);
    disp(G_standard);

    % 检查非理想项大小
    numeratorHighOrder = numNormalized(1:end-1);
    denominatorConstant = denNormalized(end);

    fprintf('连续分子高阶项：\n');
    disp(numeratorHighOrder);

    fprintf('连续分母常数项：%.6g\n', denominatorConstant);



end

%% =========================================================
%  五组K、a、b分别求算术平均值
%
%  五组数据长度不需要相同。
%  每组先单独辨识，然后每个工况具有相同权重。
% ==========================================================

K_mean = mean(K_all);
a_mean = mean(a_all);
b_mean = mean(b_all);

resultTable = table( ...
    nominalSpeed, ...
    T_all, ...
    N_all, ...
    rank_all, ...
    K_all, ...
    a_all, ...
    b_all, ...
    R2_all, ...
    RMSE_all, ...
    'VariableNames', {
        'Speed_r_min', ...
        'SampleTime_s', ...
        'DataLength', ...
        'RegressionRank', ...
        'K', ...
        'a', ...
        'b', ...
        'R2', ...
        'RMSE'
    });

fprintf('\n');
fprintf('==================================================\n');
fprintf('五组辨识结果\n');
fprintf('==================================================\n');

disp(resultTable);

fprintf('五组参数平均值：\n');
fprintf('K_mean = %.10g\n', K_mean);
fprintf('a_mean = %.10g\n', a_mean);
fprintf('b_mean = %.10g\n', b_mean);

%% =========================================================
%  式（14），建立最终平均连续传递函数
%
%                            K_mean
% G_mean(s) = --------------------------------
%              a_mean*s^3+b_mean*s^2+s
% ==========================================================

G_mean = tf( ...
    K_mean, ...
    [a_mean, b_mean, 1, 0]);

fprintf('\n最终平均连续传递函数：\n');
disp(G_mean);

%% =========================================================
%  将连续传递函数写成连续状态方程
%
% 定义：
%
% x1 = y
% x2 = dy/dt
% x3 = d2y/dt2
%
% 原微分方程：
%
% a*y''' + b*y'' + y' = K*u
%
% 连续状态方程：
%
% x1_dot = x2
% x2_dot = x3
% x3_dot = -(1/a)*x2-(b/a)*x3+(K/a)*u
% ==========================================================

Ac = [
    0,                 1,                  0;
    0,                 0,                  1;
    0,        -1/a_mean,       -b_mean/a_mean
];

Bc = [
    0;
    0;
    K_mean/a_mean
];

% 输出全部三个状态
% 第1个状态：位移
% 第2个状态：速度
% 第3个状态：加速度
Cc = eye(3);

Dc = zeros(3, 1);

continuousStateModel = ss(Ac, Bc, Cc, Dc);

fprintf('\n连续状态空间矩阵：\n');

disp('Ac =');
disp(Ac);

disp('Bc =');
disp(Bc);

disp('Cc =');
disp(Cc);

disp('Dc =');
disp(Dc);

%% =========================================================
% 生成采样周期为0.001 s的离散状态方程
%
% 使用零阶保持法：
%
% x(k+1) = A*x(k)+B*u(k)
% y(k)   = C*x(k)+D*u(k)
% ==========================================================

discreteStateModel = ...
    c2d(continuousStateModel, Ts_state, 'zoh');

A_exact = discreteStateModel.A;
B_exact = discreteStateModel.B;
C_exact = discreteStateModel.C;
D_exact = discreteStateModel.D;



A = roundSignificant(A_exact, 4);
B = roundSignificant(B_exact, 4);
C = roundSignificant(C_exact, 4);
D = roundSignificant(D_exact, 4);

fprintf('\n');
fprintf('==================================================\n');
fprintf('最终离散状态空间矩阵\n');
fprintf('采样周期Ts = %.4g s\n', Ts_state);
fprintf('==================================================\n\n');

printMatrix4g('A', A);
printMatrix4g('B', B);
printMatrix4g('C', C);
printMatrix4g('D', D);

fprintf('将以上A、B、C、D填写到Simulink的\n');
fprintf('Discrete State-Space模块中即可。\n');

%% =========================================================
%  验证状态方程对应的位移传递函数
% ==========================================================

G_check = minreal( ...
    tf(ss(Ac, Bc, [1, 0, 0], 0)));

fprintf('\n由连续状态方程反算得到的传递函数：\n');
disp(G_check);

%% =========================================================
%  局部函数1：保留指定有效数字
% ==========================================================

function outputData = roundSignificant(inputData, digitNumber)

    outputData = inputData;

    validIndex = ...
        isfinite(inputData) & ...
        inputData ~= 0;

    if ~any(validIndex, 'all')
        return;
    end

    exponentValue = ...
        floor(log10(abs(inputData(validIndex))));

    scaleValue = ...
        10.^(digitNumber - 1 - exponentValue);

    outputData(validIndex) = ...
        round(inputData(validIndex) .* scaleValue) ./ ...
        scaleValue;

end

%% =========================================================
%  局部函数2：按四位有效数字打印矩阵
% ==========================================================

function printMatrix4g(matrixName, matrixData)

    rowNumber = size(matrixData, 1);
    columnNumber = size(matrixData, 2);

    fprintf('%s = [', matrixName);

    for i = 1:rowNumber

        if i > 1
            fprintf('     ');
        end

        for j = 1:columnNumber

            fprintf('%.4g', matrixData(i, j));

            if j < columnNumber
                fprintf(', ');
            end

        end

        if i < rowNumber
            fprintf(';\n');
        else
            fprintf('];\n\n');
        end

    end

end




