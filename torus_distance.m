% ==============================
% 点到环面的几何距离
% ==============================
function dist = torus_distance(params, points)
    cx = params(1); cy = params(2); cz = params(3);
    nx = params(4); ny = params(5); nz = params(6);
    R  = params(7);    % 主半径
    r  = params(8);    % 副半径
    
    % 归一化旋转轴
    axis = [nx, ny, nz];
    axis = axis / norm(axis + 1e-8);
    
    % 向量：点 - 中心
    vec = points - [cx, cy, cz];
    
    % 投影到旋转轴
    proj_len = vec * axis';
    proj_vec = proj_len .* axis;
    
    % 径向距离（垂直于轴）
    radial_vec = vec - proj_vec;
    radial_dist = vecnorm(radial_vec, 2, 2);
    
    % 环面距离公式
    dist = abs(sqrt((radial_dist - R).^2 + proj_len.^2) - r);

end