% ==============================
% A Probabilistic Method for Torus Fitting with Applications on CAD
% Reconstruction
% 输入：N×3 三维点云
% 输出：8个环面参数 [cx,cy,cz, nx,ny,nz, R_major, r_minor]
% 算法：RANSAC初值 + Levenberg-Marquardt/Trust Region Reflection优化 + 几何距离最小化
% ==============================
clear; clc; close all;



% 1/4 小圆环面+ 大圆环面
pc_file=".\data\torus_medium_fullU_quarterV_random_800.ply";


pc=pcread(pc_file);

points=double(pc.Location);


figure;
plot3(points(:,1),points(:,2),points(:,3),'r.');


% 添加随机旋转和平移
t=unifrnd(-1,1,3,1);
r=randn(1,3);
R=r./vecnorm(r);
temp=eul2rotm(R);
point_temp = temp * points' + t;

points=point_temp';



%% 2. 执行环面拟合
fprintf('===== 开始环面拟合 =====\n');

[opt_params_clustering, init_params_clustering] =fit_torus_clustering(points);
visualize_torus(points, opt_params_clustering);


%% 4. 打印参数
fprintf('\n===== 拟合结果 =====\n');
fprintf('中心: [%.3f, %.3f, %.3f]\n', opt_params_clustering(1), opt_params_clustering(2), opt_params_clustering(3));
fprintf('旋转轴: [%.3f, %.3f, %.3f]\n', opt_params_clustering(4), opt_params_clustering(5), opt_params_clustering(6));
fprintf('主半径 R: %.3f\n', opt_params_clustering(7));
fprintf('副半径 r: %.3f\n', opt_params_clustering(8));
