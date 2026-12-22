function prepare_figure9(meshFile,outputDir)
% Rebuild the observed and preprocessed aeromagnetic anomalies in Figure 9 from GSJ mesh 5941.
% Install the three local terrain matrices before running this optional check.
root = fileparts(fileparts(mfilename('fullpath')));
data = fullfile(root,'02_Data','Field');
if nargin < 2
    outputDir = fullfile(root,'03_Results','Runs','rebuilt-field');
end
assert(~isfolder(outputDir) && ~isfile(outputDir),'Choose a new output directory.');
assert(isfile(meshFile),'Provide the path to the original GSJ 5941.mgc file.');
fid = fopen(fullfile(data,'grid.txt'),'r');
grid = fscanf(fid,'%f');
fclose(fid);
bounds = reshape(grid(4:7),[2 2])';
assert(isequal(diff(bounds,1,2),[13000;26000]));
[X,Y] = meshgrid(bounds(1,1):500:bounds(1,2),bounds(2,1):500:bounds(2,2));
assert(isequal(size(X),[53 27]));
xx = readmatrix(fullfile(data,'Xdem.csv'));
yy = readmatrix(fullfile(data,'Ydem.csv'));
zz = readmatrix(fullfile(data,'Zdem.csv'));
assert(isequal(size(xx),[869 435],size(yy),size(zz)), 'Unexpected terrain grid.');
terrain = griddata(xx(:),yy(:),zz(:),X,Y,'nearest');
% Original 500 m coordinate grids were passed through writematrix before interpolation.
X = reshape(sscanf(sprintf('%.15g\n',X(:)),'%f'),size(X));
Y = reshape(sscanf(sprintf('%.15g\n',Y(:)),'%f'),size(Y));
[anomaly,flight] = regional_survey(data,meshFile,X,Y);
assert(all(flight>terrain,'all') && max(zz(:))<1500);
target = 1500;
% The field data store (east, north, down). Declination is measured from north towards east.
direction = [cosd(53.7)*sind(-8.1), cosd(53.7)*cosd(-8.1), sind(53.7)];
unit = terrain_response(X,Y,terrain,flight,target,[26 52 15],direction);
candidates = (-1:0.01:1)';
[~,idx] = min(mean(abs(anomaly(:)-unit(:)*candidates.'),1));
background = candidates(idx);
corrected = anomaly - background*unit;
depth = max(max(flight,[],'all')-target+500,3*500);
continued = equivalent_source_continuation2(X,Y,flight,corrected,target,depth,0.1);
edge = @(v) (max(v(:))-min(v(:))-abs(2*v-(min(v(:))+max(v(:)))))/2;
taper = @(v) (1-cos(pi*min(edge(v)/2000,1)))/2;
window = taper(X).*taper(Y);
field = lowpass_gaussian_2d(continued.*window,500,500,2000);
% These are the base weights. The inversion also applies a cosine taper over the outer 2 km.
weight = 1e9./hypot(1,0.02*field(:));
obs = [X(:),Y(:),-target*ones(numel(X),1),field(:)*1e-9,weight,field(:)*1e-9];
assert(isequal(size(obs),[1431 6]) && all(isfinite(obs),'all') && all(weight>0));
assert(max(abs(obs(:,5).*hypot(1e-9,0.02*obs(:,4))-1))<1e-12);

% Keep all rebuilt values separate from the paper inputs and plot tables.
reference = readmatrix(fullfile(root,'03_Results','Field','Figure9.csv'));
plotData = [X(:),Y(:),anomaly(:),field(:),reference(:,5)];
delta = max(abs(plotData(:,3:4)-reference(:,3:4)),[],1);
assert(isequal(plotData(:,1:2),reference(:,1:2)), 'Station grid mismatch.');
fprintf('Maximum absolute differences in nT: surface %.6g, processed %.6g.\n',delta);
assert(all(delta < 1e-7),'Check the source grid, projection and local DEM.');
mkdir(outputDir);
writematrix(obs,fullfile(outputDir,'observations.txt'),'Delimiter','space');
T = array2table(plotData,'VariableNames',{'easting_m','northing_m','observed_nT','processed_nT','block'});
mkdir(fullfile(outputDir,'Field'));
writetable(T,fullfile(outputDir,'Field','Figure9.csv'));
Figure_09(outputDir);
end

function [anomaly,flight] = regional_survey(data,meshFile,X,Y)
coords = load(fullfile(data,'projection.mat'),'zone');
zone = coords.zone;
d = readmatrix(meshFile,'FileType','text');
assert(isequal(size(zone),[2 401*601]) && size(d,1)>=24686+600*41 && size(d,2)==10);
east = zone(1,:)'*1000;
north = zone(2,:)'*1000;
mag = unpack(d,3);
height = unpack(d,24646);
ok = isfinite(east) & isfinite(north) & isfinite(mag) & isfinite(height) & ...
     abs(mag-9999.9)>1e-8 & abs(height-9999.9)>1e-8;
F = scatteredInterpolant(east(ok),north(ok),mag(ok),'linear','nearest');
anomaly = F(X,Y);
F.Values = height(ok);
flight = F(X,Y);
assert(all(isfinite(anomaly),'all') && all(isfinite(flight),'all'));
end

function values = unpack(raw,start)
% Each of the 601 columns is stored in 41 rows with 9 trailing padding values.
matrix = reshape(raw(start:start+601*41-1,:).',410,601);
values = reshape(matrix(1:401,:),[],1);
end

function [coor_vertices, elements_facets, elements] = Cubic_mesh(left, right, lower, upper, bottom, top, N_x, N_y, N_z)

    % Vertex coordinates.
    x = linspace(left, right, N_x+1)';
    y = linspace(lower, upper, N_y+1)';
    z = linspace(bottom, top, N_z+1)';

    X = repmat(repelem(x, N_y+1), N_z+1, 1);
    Y = repmat(repmat(y, N_x+1, 1), N_z+1, 1);
    Z = repelem(z, (N_x+1)*(N_y+1));
    coor_vertices = [X'; Y'; Z'];

    % Vertex indices on a quadrilateral face.
    n = 1:N_x*N_y;
    columns = floor((n-1)/N_y) + 1;
    rows = mod(n-1, N_y) + 1;

    T = [ (columns-1)*(N_y+1) + rows + 1;
          (columns-1)*(N_y+1) + rows;
           columns*(N_y+1) + rows;
           columns*(N_y+1) + rows + 1 ];

    % Repeat the faces at all depth levels.
    offset = (0:N_z) * (N_x+1)*(N_y+1);
    T1 = repmat(T, 1, N_z+1) + repelem(offset, size(T,2));

    % Eight vertices of each cell.
    elements = [T1(:, 1:end-N_x*N_y); T1(:, N_x*N_y+1:end)];

    % Six faces of each cell.
    face_indices = [2,3,4,1; 6,7,8,5; 2,3,7,6; 3,4,8,7; 4,1,5,8; 1,2,6,5]';
    elements_facets = reshape(elements(face_indices(:), :), 4, []);
end

function [data_level, X_level, Y_level, Z_level] = equivalent_source_continuation2(X, Y, Z_obs, data_obs, Z_target, eq_depth, lambda)
% Continue the terrain-corrected anomalies to a constant elevation using equivalent sources.
% Coordinates and distances are in metres, with elevation positive upwards.

    % Check dimensions and flatten the observation arrays.
    if ~isequal(size(X), size(Y), size(Z_obs), size(data_obs))
        error('X, Y, Z_obs and data_obs must have identical dimensions.');
    end

    [ny, nx] = size(X);
    N = ny * nx;

    X_vec = X(:);
    Y_vec = Y(:);
    Z_obs_vec = Z_obs(:);
    d_obs = data_obs(:);

    % Place one source beneath each observation.
    X_eq = X_vec;
    Y_eq = Y_vec;
    Z_eq = Z_obs_vec - eq_depth;

    if Z_target <= max(Z_eq)
        error('Target (z = %g) must lie above all sources (max z = %g). Increase eq_depth.', Z_target, max(Z_eq));
    end

    fprintf('Building the survey matrix (%d x %d) ...\n', N, N);

    % Build the kernel G = dz / r^3 at the flight surface.
    G_obs = zeros(N, N);
    for i = 1:N
        dx = X_vec(i) - X_eq;
        dy = Y_vec(i) - Y_eq;
        dz = Z_obs_vec(i) - Z_eq;

        r2 = dx.^2 + dy.^2 + dz.^2;
        r2(r2 == 0) = eps;
        G_obs(i, :) = dz' ./ (r2.^1.5)';
    end

    % Solve the damped normal equations without forming the normal matrix.
    fprintf('Solving for the equivalent sources (lambda = %g) ...\n', lambda);

    scale_factor = max(sum(G_obs.^2, 1));
    if scale_factor == 0 || isnan(scale_factor)
        scale_factor = 1;
    end

    b = G_obs' * d_obs;

    A_fun = @(x) G_obs' * (G_obs * x) + (lambda * scale_factor) * x;

    [m, flag, relres, iter] = pcg(A_fun, b, 1e-6, 300);

    if flag == 0
        fprintf('PCG converged in %d iterations with relative residual %g.\n', iter, relres);
    else
        error('PCG did not converge (flag %d, relative residual %g).', flag, relres);
    end

    d_pred = G_obs * m;
    rmse = sqrt(mean((d_pred - d_obs).^2));
    fprintf('Equivalent source RMSE = %.4f\n', rmse);

    % Evaluate the continued field one row at a time.
    fprintf('Evaluating the field on the target plane (z = %g) ...\n', Z_target);

    X_level = X;
    Y_level = Y;
    Z_level = Z_target * ones(size(X));
    Z_level_vec = Z_level(:);

    d_level = zeros(N, 1);

    for i = 1:N
        dx = X_vec(i) - X_eq;
        dy = Y_vec(i) - Y_eq;
        dz = Z_level_vec(i) - Z_eq;

        r2 = dx.^2 + dy.^2 + dz.^2;
        r2(r2 == 0) = eps;

        G_row = dz' ./ (r2.^1.5)';
        d_level(i) = G_row * m;
    end

    % Restore the observation grid.
    data_level = reshape(d_level, ny, nx);

    fprintf('Continuation complete.\n');
end

function data_filt = lowpass_gaussian_2d(data, dx, dy, cutoff_wavelength)
    [Ny, Nx] = size(data);
    % Use the original frequency grid for both odd and even grid sizes.
    fx = (-Nx/2 : Nx/2-1) / (Nx*dx);
    fy = (-Ny/2 : Ny/2-1) / (Ny*dy);
    [FX, FY] = meshgrid(fx, fy);
    freq_sq = FX.^2 + FY.^2;

    % Set the amplitude at the cutoff frequency to one half.
    sigma_k = 1 / (cutoff_wavelength * sqrt(2*log(2)));
    H = exp(-freq_sq / (2 * sigma_k^2));

    % Apply the filter in the Fourier domain.
    F = fftshift(fft2(data));
    F_filt = F .* H;

    % Transform back to the spatial domain.
    data_filt = real(ifft2(ifftshift(F_filt)));
end

function unit_nT = terrain_response(x,y,terrain,reference_z,plane_height,n_cells,direction)
% Unit magnetization of rock between sea level and terrain at the cell centres.
nx = n_cells(1); ny = n_cells(2); nz = n_cells(3);
x0 = min(x(:)); x1 = max(x(:));
y0 = min(y(:)); y1 = max(y(:));
[vertices,~,cells] = Cubic_mesh(x0,x1,y0,y1,-plane_height,0,nx,ny,nz);
hx = (x1-x0)/nx;
hy = (y1-y0)/ny;
hz = plane_height/nz;
centres = Cubic_mesh(x0+hx/2,x1-hx/2,y0+hy/2,y1-hy/2,-plane_height+hz/2,-hz/2,nx-1,ny-1,nz-1);
terrain_depth = scatteredInterpolant(x(:),y(:),-terrain(:),'linear','nearest');
in_rock = centres(3,:) >= terrain_depth(centres(1,:),centres(2,:));
xobs = x(:); yobs = y(:); zobs = -reference_z(:);

east = direction(1); north = direction(2); down = direction(3);
g1 = 2*north*down;
g2 = 2*east*down;
g3 = 2*east*north;
g4 = down^2-north^2;
g5 = down^2-east^2;
unit_T = zeros(numel(x),1);
for n = find(in_rock)
    corners = vertices(:,cells(:,n));
    bounds = [min(corners,[],2) max(corners,[],2)];
    response = zeros(numel(x),1);
    for i = 1:2
        for j = 1:2
            for k = 1:2
                dx = bounds(1,i)-xobs;
                dy = bounds(2,j)-yobs;
                dz = bounds(3,k)-zobs;
                dx(dx==0)=1e-150; dy(dy==0)=1e-150; dz(dz==0)=1e-150;
                radius = sqrt(dx.*dx+dy.*dy+dz.*dz);
                dxr = max(dx+radius,1e-150);
                dyr = max(dy+radius,1e-150);
                dzr = max(dz+radius,1e-150);
                corner = g1*log(dxr)+g2*log(dyr)+g3*log(dzr) ...
                    + g4*atan(dx.*dz./(radius.*dy))+g5*atan(dy.*dz./(radius.*dx));
                response = response + 1e-7*(-1)^(i+j+k)*corner;
            end
        end
    end
    unit_T = unit_T+response;
end
unit_nT = reshape(unit_T*1e9,size(x));
end
