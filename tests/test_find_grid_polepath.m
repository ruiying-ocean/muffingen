function tests = test_find_grid_polepath
tests = functiontests(localfunctions);
end


function testRepairsTwoCellPolarNotch(testCase)
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'source'));

grid_mask = polarFailureMask();
grid_fmask = grid_mask;
grid_fmask(grid_mask == 1) = 0.9;
grid_fmask(12,3) = 0.1;

[fills,info] = find_grid_polepath(grid_mask,grid_fmask,[],true);
verifyEqual(testCase,nnz(fills),1);
verifyEqual(testCase,fills(12,3),1);
verifyEqual(testCase,info.n_bad_after,0);

fixed_mask = grid_mask - fills;
[second_fills,~] = find_grid_polepath(fixed_mask,grid_fmask,[],true);
verifyEqual(testCase,nnz(second_fills),0);

[islands,n_islands,i_islands] = find_grid_islands(fixed_mask);
borders = find_grid_borders(fixed_mask);
[islands,n_islands,i_islands,i_poles] = find_grid_islands_update( ...
    islands,n_islands,i_islands,borders,true);
borders = find_grid_borders_update(borders,islands,fixed_mask,n_islands);
[borders,opt_user] = find_grid_borders_check(borders,fixed_mask,false);
verifyFalse(testCase,opt_user);
verifyWarningFree(testCase,@()find_grid_paths(borders,n_islands,i_poles));
end


function testHonoursProtectedOcean(testCase)
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'source'));

grid_mask = polarFailureMask();
protected = false(12,12);
protected(12,:) = (grid_mask(12,:) == 1);

[fills,info] = find_grid_polepath(grid_mask,grid_mask,protected,true);
verifyEqual(testCase,nnz(fills),0);
verifyGreaterThan(testCase,info.n_bad_after,0);
end


function testLeavesTraversablePolarNotchAlone(testCase)
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'source'));

grid_mask = ones(12,12);
grid_mask(3:5,7:10) = 0;
grid_mask(12,[1:4 7:12]) = 0;

[fills,info] = find_grid_polepath(grid_mask,grid_mask,[],true);
verifyTrue(testCase,info.path_valid_before);
verifyEqual(testCase,nnz(fills),0);
end


function grid_mask = polarFailureMask()
grid_mask = ones(12,12);
grid_mask(3:6,7:11) = 0;          % larger island: border #1 is ignored
grid_mask(10,1) = 0;
grid_mask(11,[7 9]) = 0;
grid_mask(12,[1 4 5 7 9:12]) = 0; % non-closing southern polar border
end
