% ==============================
% 可视化：点云 + 拟合环面
% ==============================
function visualize_torus(points, params)
    cx = params(1); cy = params(2); cz = params(3);
    nx = params(4); ny = params(5); nz = params(6);
    R  = params(7);
    r  = params(8);
    
    % 生成环面网格
    res = 50;
    [theta,phi] = meshgrid(linspace(0,2*pi,res), linspace(0,2*pi,res));
    x0 = (R + r*cos(phi)) .* cos(theta);
    y0 = (R + r*cos(phi)) .* sin(theta);
    z0 = r*sin(phi);
    
    % 旋转到目标轴
    z_axis = [0,0,1];
    axis_torus = [nx,ny,nz]; axis_torus = axis_torus/norm(axis_torus+1e-8);
    if norm(axis_torus - z_axis) > 1e-6
        v = cross(z_axis, axis_torus);
        s = norm(v);
        c = dot(z_axis, axis_torus);
        skew = [0,-v(3),v(2); v(3),0,-v(1); -v(2),v(1),0];
        rot = eye(3) + skew + skew^2*((1-c)/(s^2+1e-8));
        
        pts = [x0(:), y0(:), z0(:)];
        pts_rot = (rot * pts')';
        x0 = reshape(pts_rot(:,1), res, res);
        y0 = reshape(pts_rot(:,2), res, res);
        z0 = reshape(pts_rot(:,3), res, res);
    end
    
    % 平移
    x0 = x0 + cx;
    y0 = y0 + cy;
    z0 = z0 + cz;
    
    % 绘图
    figure('Color','w');
    axis equal;
    scatter3(points(:,1), points(:,2), points(:,3), 8, [0.2,0.6,0.9], 'filled');
    hold on; grid on; 
    surf(x0,y0,z0, 'FaceColor',[0.9,0.2,0.2], 'EdgeColor','none', 'FaceAlpha',0.7);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('Torus Fitting Result');%(U, 1/4 V) (1/2 U, 1/4 V) (Inner 1/4 U, 1/4 V) (Outer 1/4 U, 1/4 V)
    lighting gouraud; camlight; view(3);
    
end