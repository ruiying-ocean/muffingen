function [grid_cells,info] = find_grid_polepath(grid_mask,grid_fmask,protected_ocean,opt_makepoleswide)
% FIND_GRID_POLEPATH Find minimal polar ocean-to-land changes needed for paths.
%
% GRID_CELLS is 1 where a polar ocean cell should become land. Only cells
% on the first or last row are considered, and protected ocean skeleton
% cells are never changed.

if nargin < 2 || isempty(grid_fmask), grid_fmask = grid_mask; end
if nargin < 3 || isempty(protected_ocean), protected_ocean = false(size(grid_mask)); end
if nargin < 4, opt_makepoleswide = false; end
if ~isequal(size(grid_mask),size(grid_fmask),size(protected_ocean))
    error('Mask, fractional mask, and protected-ocean grids must have the same size.');
end

[jmax,imax] = size(grid_mask);
grid_cells = zeros(jmax,imax);
working_mask = grid_mask;
[path_valid,bad_j,~] = local_path_status(working_mask,opt_makepoleswide);
info.path_valid_before = path_valid;
info.n_bad_before = length(bad_j);

for pass = 1:(2*imax)
    [path_valid,bad_j,~] = local_path_status(working_mask,opt_makepoleswide);
    if path_valid || isempty(bad_j), break; end
    if any((bad_j > 3) & (bad_j < jmax-2)), break; end

    pole_rows = [1 jmax];
    pole_rows = pole_rows([any(bad_j <= 3) any(bad_j >= jmax-2)]);
    candidates = [];
    for j = pole_rows
        pole_mask = working_mask(j,:);
        beside_land = (circshift(pole_mask,[0 1]) == 0) | ...
                      (circshift(pole_mask,[0 -1]) == 0);
        candidate_i = find((pole_mask == 1) & beside_land & ~protected_ocean(j,:));
        candidates = [candidates; [candidate_i(:) repmat(j,length(candidate_i),1)]]; %#ok<AGROW>
    end

    best = [];
    for n = 1:size(candidates,1)
        i = candidates(n,1);
        j = candidates(n,2);
        trial_mask = working_mask;
        trial_mask(j,i) = 0;
        [trial_valid,trial_bad_j,~] = local_path_status( ...
            trial_mask,opt_makepoleswide);
        if trial_valid || length(trial_bad_j) < length(bad_j)
            % Prefer a completed path, then the most land-like source cell.
            rank = [~trial_valid length(trial_bad_j) grid_fmask(j,i) j i];
            if isempty(best) || local_rank_less(rank,best(1:5))
                best = [rank i j];
            end
        end
    end
    if isempty(best), break; end

    i = best(6);
    j = best(7);
    working_mask(j,i) = 0;
    grid_cells(j,i) = 1;
end

[path_valid,bad_j,~] = local_path_status(working_mask,opt_makepoleswide);
if ~path_valid
    grid_cells(:) = 0;
    info.n_bad_after = info.n_bad_before;
else
    info.n_bad_after = length(bad_j);
end
info.path_valid_after = path_valid;
info.n_changed = nnz(grid_cells);
[info.changed_j,info.changed_i] = find(grid_cells);
end


function [path_valid,bad_j,bad_i] = local_path_status(grid_mask,opt_makepoleswide)
evalc('[grid_islands,n_islands,i_islands] = find_grid_islands(grid_mask);');
grid_borders = find_grid_borders(grid_mask);
update_command = sprintf(['[grid_islands,n_islands,i_islands,i_poles] = ' ...
    'find_grid_islands_update(grid_islands,n_islands,i_islands,' ...
    'grid_borders,%d);'],opt_makepoleswide);
evalc(update_command);
grid_borders = find_grid_borders_update( ...
    grid_borders,grid_islands,grid_mask,n_islands);
[grid_borders,~] = find_grid_borders_check( ...
    grid_borders,grid_mask,false,true);

bad_j = [];
bad_i = [];
for island = 2:n_islands
    border = (grid_borders == island);
    degree = double(circshift(border,[0 1])) + ...
             double(circshift(border,[0 -1]));
    degree(2:end,:) = degree(2:end,:) + border(1:end-1,:);
    degree(1:end-1,:) = degree(1:end-1,:) + border(2:end,:);
    [loc_j,loc_i] = find(border & (degree ~= 2));
    bad_j = [bad_j; loc_j]; %#ok<AGROW>
    bad_i = [bad_i; loc_i]; %#ok<AGROW>
end

n_paths = [];
n_after = [];
grid_paths = [];
try
    evalc(['[n_paths,v_paths,n_after,grid_paths] = ' ...
        'find_grid_paths(grid_borders,n_islands,i_poles,true);']);
    path_valid = isequal(size(grid_paths),size(grid_mask)) && ...
        isequal(length(n_paths),n_after);
catch
    path_valid = false;
end
end


function tf = local_rank_less(a,b)
tf = false;
for n = 1:length(a)
    if a(n) < b(n), tf = true; return; end
    if a(n) > b(n), return; end
end
end
