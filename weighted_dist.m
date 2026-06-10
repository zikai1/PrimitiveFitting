function [value] = weighted_dist(params,p,points)

 value = p .^ (1 / 2).* torus_distance(params, points);

end