



num = 20000;
den = [1 120 2200 20000];

G = tf(num, den);

fprintf('输入的连续传递函数 G(s) 为：\n');
disp(G);

%% =========================================================
% 手动构造连续状态空间模型
% =========================================================
%
% 定义状态变量：
%
% x1 = y
% x2 = y_dot
% x3 = y_ddot
%
% 则：
%
% x1_dot = x2
% x2_dot = x3
% x3_dot = -20000*x1 -2200*x2 -120*x3 + 20000*u
%
% 所以：
%
% x_dot = Ac*x + Bc*u
% y_out = Cc*x + Dc*u
%
% 这里输出全部三个状态：
% 第1个输出：位移
% 第2个输出：速度
% 第3个输出：加速度
% ==========================================================

Ac = [0      1      0;
      0      0      1;
     -20000 -2200 -120];

Bc = [0;
      0;
      20000];

Cc = [1 0 0;
      0 1 0;
      0 0 1];

Dc = [0;
      0;
      0];

fprintf('\n连续状态空间矩阵：\n');
disp('Ac = ');
disp(Ac);

disp('Bc = ');
disp(Bc);

disp('Cc = ');
disp(Cc);

disp('Dc = ');
disp(Dc);

%% =========================================================
%   建立连续状态空间系统
% ==========================================================

sys_c = ss(Ac, Bc, Cc, Dc);

%% =========================================================
%   采样时间
% ==========================================================

Ts = 0.001;

%% =========================================================
%  零阶保持法离散化
% ==========================================================

sys_d = c2d(sys_c, Ts, 'zoh');

A_exact = sys_d.A;
B_exact = sys_d.B;
C_exact = sys_d.C;
D_exact = sys_d.D;

a = roundSignificant(A_exact, 4);
b = roundSignificant(B_exact, 4);
c = roundSignificant(C_exact, 4);
d = roundSignificant(D_exact, 4);

%% =========================================================
%  输出结果
% ==========================================================

fprintf('\n==================================================\n');
fprintf('采样周期 Ts = %.4g s 的离散状态空间矩阵\n', Ts);
fprintf('==================================================\n\n');

printMatrix4g('A', A);
printMatrix4g('B', B);
printMatrix4g('C', C);
printMatrix4g('D', D);

fprintf('离散状态方程为：\n');
fprintf('x(k+1) = A*x(k) + B*u(k)\n');
fprintf('y(k)   = C*x(k) + D*u(k)\n');



%% =========================================================
%  局部函数1：保留指定有效数字
% ==========================================================

function outputData = roundSignificant(inputData, digitNumber)

    outputData = inputData;
    validIndex = isfinite(inputData) & inputData ~= 0;

    if ~any(validIndex, 'all')
        return;
    end

    exponentValue = floor(log10(abs(inputData(validIndex))));
    scaleValue = 10.^(digitNumber - 1 - exponentValue);

    outputData(validIndex) = ...
        round(inputData(validIndex) .* scaleValue) ./ scaleValue;

end

%% =========================================================
%  局部函数2：打印矩阵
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