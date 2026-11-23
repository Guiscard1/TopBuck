%% FUNCTION prepcoarse - PREPARE MG PROLONGATION OPERATOR
function [Pu] = prepcoarse2D(nex,ney)
% Assemble state variable prolongation for 2D structured grid
maxnum = nex * ney * 10; % Reduced factor for 2D
iP = zeros(maxnum, 1);
jP = zeros(maxnum, 1);
sP = zeros(maxnum, 1);

% Coarse grid dimensions
nexc = nex / 2;
neyc = ney / 2;

% Weights for fixed distances to neighbors on a structured grid
% In 2D, we use 1.0, 0.5, and 0.25 for distances 0, 1, and sqrt(2) respectively
vals = [1, 0.5, 0.25];

cc = 0;
for nx = 1:nexc + 1
    for ny = 1:neyc + 1
        % Column index in coarse grid
        col = (nx - 1) * (neyc + 1) + ny;
        
        % Coordinate on fine grid
        nx1 = nx * 2 - 1;
        ny1 = ny * 2 - 1;
        
        % Loop over fine nodes within the rectangular domain
        for k = max(nx1 - 1, 1):min(nx1 + 1, nex + 1)
            for l = max(ny1 - 1, 1):min(ny1 + 1, ney + 1)
                % Row index in fine grid
                row = (k - 1) * (ney + 1) + l;
                
                % Calculate squared distance and assign weights
                dist_sq = (nx1 - k)^2 + (ny1 - l)^2;
                
                % Determine index based on squared distance
                if dist_sq == 0      % Same node
                    ind = 1;
                elseif dist_sq == 1  % Adjacent node (distance 1)
                    ind = 2;
                else                 % Diagonal node (distance sqrt(2))
                    ind = 3;
                end
                
                % Add entries for both x and y degrees of freedom
                cc = cc + 1;
                iP(cc) = 2 * row - 1;
                jP(cc) = 2 * col - 1;
                sP(cc) = vals(ind);
                
                cc = cc + 1;
                iP(cc) = 2 * row;
                jP(cc) = 2 * col;
                sP(cc) = vals(ind);
            end
        end
    end
end

% Assemble matrix
Pu = sparse(iP(1:cc), jP(1:cc), sP(1:cc));
end
