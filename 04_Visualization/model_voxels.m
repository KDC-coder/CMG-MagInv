function model_voxels(page,M,box,spacing,top,limits,field)
%MODEL_VOXELS Display exposed faces of thresholded cells in an oblique view.
% All positions in the projection use [east north depth] in grid cells.
if field
    threshold = 0.5;
    a = 0.55;
    s = 0.47;
    ticks = [0 2 4];
    label = 'Depth (km)';
    compass = 'EN';
else
    threshold = 0.2;
    a = 0.857;
    s = 0.45;
    ticks = [0 150 300];
    label = 'z (m)';
    compass = 'yx';
end
b = sqrt(1-a^2);
c = sqrt(1-s^2);
P = [a s*b; b -s*a; 0 c];
[nz,nn,ne] = size(M);
corners = [0 0 0;0 nn 0;ne nn 0;ne 0 0;0 0 0;0 0 nz];
extent = [corners(1:4,:);corners(1:4,:)+[0 0 nz]]*P;
span = max(extent)-min(extent);
scale = min(box(3:4)./span);
offset = box(1:2)+(box(3:4)-span*scale)/2-min(extent)*scale;

% Exclude internal faces and the three faces turned away from the viewer.
mask = isfinite(M) & abs(M)>=threshold;
[iz,in,ie] = ind2sub(size(mask),find(mask));
cells = [ie in iz]-1;
visible = cat(3,~mask(:,:,2:end),true(nz,nn,1));
east = visible(mask);
visible = cat(2,true(nz,1,ne),~mask(:,1:end-1,:));
south = visible(mask);
visible = cat(1,true(1,nn,ne),~mask(1:end-1,:,:));
above = visible(mask);
[ic,side] = find([east south above]);

% Sort visible faces from back to front. Each row of the corner arrays
% describes the four vertices of an east, south or upper face.
[~,order] = sort(cells(ic,:)*[c*b;-c*a;-s]);
ic = ic(order);
side = side(order);
east = [1 1 1 1;0 1 1 0;0 1 1 0];
north = [0 1 1 0;0 0 0 0;0 0 1 1];
depth = [0 0 1 1;0 0 1 1;0 0 0 0];
E = cells(ic,1)+east(side,:);
N = cells(ic,2)+north(side,:);
D = cells(ic,3)+depth(side,:);
vertices = [E(:) N(:) D(:)]*P*scale+offset;
faces = reshape(1:numel(E),size(E));
palette = jet(256);
index = 1+floor(256*(M(mask)-limits(1))/diff(limits));
shade = [0.85;0.94;1];
rgb = palette(max(1,min(256,index(ic))),:).*shade(side);
% Render the faces at 576 dpi. Keep the frame, ticks and labels as vectors.
resolution = 8;
pixels = paint_faces((vertices-box(1:2))*resolution+0.5,faces,side,rgb, ...
    round(resolution*box(3:4)));
image(page,'XData',box(1)+[0.5 size(pixels,2)-0.5]/resolution, ...
    'YData',box(2)+[0.5 size(pixels,1)-0.5]/resolution,'CData',pixels);

frame = corners*P*scale+offset;
line(page,frame(:,1),frame(:,2),'Color',[0.36 0.36 0.36],'LineWidth',0.52);
for z = ticks
    xy = [0 0 (z-top)/spacing]*P*scale+offset;
    line(page,xy(1)+[-2.4 0],xy(2)*[1 1],'Color','k');
    text(page,xy(1)-4,xy(2),num2str(z),'HorizontalAlignment','right','FontSize',8.5);
end
text(page,box(1)-16,box(2)+0.63*box(4),label,'FontSize',8.6, ...
    'Rotation',90,'HorizontalAlignment','center');
model_compass(page,[151 box(2)+box(4)-8],25*P(1:2,:),compass);
end

function pixels = paint_faces(vertices,faces,side,rgb,dims)
% Each of the three orientations has a common parallelogram footprint.
% Test pixel centres in the local coordinates of the two face edges.
width = dims(1);
height = dims(2);
nearest = zeros(width*height,1);
for k = 1:3
    group = find(side==k);
    if isempty(group), continue; end
    shape = vertices(faces(group(1),:),:);
    shape = shape-shape(1,:);
    basis = shape([2 4],:)\eye(2);
    lo = floor(min(shape));
    hi = ceil(max(shape))+1;
    [dx,dy] = ndgrid(lo(1):hi(1),lo(2):hi(2));
    origin = vertices(faces(group,1),:);
    x = floor(origin(:,1))+dx(:).';
    y = floor(origin(:,2))+dy(:).';
    u = (x-origin(:,1))*basis(1,1)+(y-origin(:,2))*basis(2,1);
    v = (x-origin(:,1))*basis(1,2)+(y-origin(:,2))*basis(2,2);
    inside = x>=1 & x<=width & y>=1 & y<=height & ...
        u>=-1e-10 & u<=1+1e-10 & v>=-1e-10 & v<=1+1e-10;
    [row,~] = find(inside);
    idx = y(inside)+(x(inside)-1)*height;
    % Faces are sorted by visibility, so the highest index is nearest.
    nearest = max(nearest,accumarray(idx,group(row),[width*height 1],@max,0));
end
palette = uint8(255*[1 1 1;rgb]);
pixels = reshape(palette(1+nearest,:),height,width,3);
end
