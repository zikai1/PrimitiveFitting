% ==============================
% 主拟合函数
% ==============================
function [params, init_params] = fit_torus_clustering(points)
    % 1. RANSAC + PCA 初值估计
    init_params = torus_initial_guess(points);
    

    % optimization settings of trust-region-reflective
     options = optimoptions('lsqnonlin', 'Algorithm', 'trust-region-reflective', 'Display', 'off', 'MaxIterations', 2);
    
     % optimization settings of levenberg-marquardt
%    options = optimoptions('lsqnonlin', 'Algorithm', 'levenberg-marquardt', 'Display', 'off', 'MaxIterations', 2);


    % Set bounding volume for the outlier space L1xL2xL3
    x_rot0=points(:,1);
    y_rot0=points(:,2);
    z_rot0=points(:,3);
    V = (max(x_rot0) - min(x_rot0)) * (max(y_rot0)- min(y_rot0)) * (max(z_rot0) - min(z_rot0));

    % Set outlier probability density (uniform distribution)
    p0 = 1 / V;

    w = 0.1;  %  OutlierRatio;
    sigma2 = V ^ (1 / 3) / 10;% sigma2 initialization
    lambda=10; % entropy regularization to enhance function convexity


    params=init_params;
    cost=100;
    tolerance=1e-3;
    relative_tolerance=1e-1;
    iter_num=100;

    for iter=1:iter_num

        % point2torus distance
        dist=torus_distance(params, points);

        % fuzzy correspondence
        p = fuzzy_correspendence(dist, sigma2, w, p0,lambda);

        % weighted distance
        fun = @(params) weighted_dist(params,p,points);

        % 执行优化
        [params_n, cost_n] = lsqnonlin(fun, params, [], [], options);

        % Update sigma^2  according to the cost 
        sigma2_n = cost_n / (3 * sum(p)); % sigma2 has a closed-form solution

         % evaluate relative cost decrease
        relative_cost = (cost - cost_n) / cost_n;  

        if (cost_n < tolerance && iter > 1) ||(relative_cost < relative_tolerance )
            params = params_n;
            break
        end

        cost = cost_n;
        params = params_n;
        sigma2 = sigma2_n;
        


    end
    
end



% ==============================
% RANSAC 初值估计
% ==============================
function init_params = torus_initial_guess(points)
    n_iter = 100;         % RANSAC迭代次数
    n_sample = 15;        % 每次采样点数
    min_err = inf;
    best_p = zeros(1,8);
    
    N = size(points,1);
    for i = 1:n_iter
        % 随机采样
        idx = randperm(N, n_sample);
        sample = points(idx,:);
        
        % PCA 求旋转轴
        [centroid, ~, axis] = pca_alignment(sample);

        % 估计主半径 R
            vec = points - centroid;
            proj = (vec * axis') .* axis;
            radial_vec = vec - proj;
            radial_dist = vecnorm(radial_vec, 2, 2);
            R_est = median(radial_dist);
            
            % 估计副半径 r
            r_est = median(abs(radial_dist - R_est)) + 1e-8;
            
            % 构造参数
            p = [centroid, axis, R_est, r_est];
            
            % 计算误差
            err = mean(abs(torus_distance(p, points)));
            if err < min_err
                min_err = err;
                best_p = p;
            end



    end
    init_params = best_p;
end

% ==============================
% PCA 坐标系对齐
% ==============================
function [centroid, rot_mat, main_axis] = pca_alignment(points)
    centroid = mean(points,1);
    points_centered = points - centroid;
    [V,~] = eig(cov(points_centered));
    
    % 按特征值升序排列，取最小特征值方向为旋转轴
    V = fliplr(V);
    if det(V) < 0
        V(:,3) = -V(:,3);
    end
    rot_mat = V';
    main_axis = V(:,3)';  % 环面旋转轴

end

