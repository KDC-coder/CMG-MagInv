function fig = model_sections(models,bodies)
%MODEL_SECTIONS Four model rows and two matching sections per row.
% The paper uses x north and y east. The MAT files store synthetic models as
% (depth, north, east) and field models as (depth, east, north). Depth increases downwards.
field = isempty(bodies);
if field
    prefix = 'f';
    unit = 1000;
    limits = [-1.2 4.2];
    centres = [111 288 476];
    headings = {'Recovered magnetization','Depth 1.0625 km','Easting 555 km'};
    ticks3d = [-1.2 0 1.2 2.4 3.6 4.2];
    ticks2d = -1.2:0.6:4.2;
else
    prefix = 's';
    unit = 1;
    limits = [-1.4 1.4];
    centres = [111 292 495];
    headings = {'Recovered magnetization','z = 101.25 m','y = 153.75 m'};
    ticks3d = -1.4:0.7:1.4;
    ticks2d = [-1.4 -1 -0.6 -0.2 0 0.2 0.6 1 1.4];
end
[fig,page] = model_page(596,666);
for k = 1:3
    text(page,centres(k),9,headings{k},'FontWeight','bold', ...
        'HorizontalAlignment','center','FontSize',11);
end
keys = {'q1','q2','q3','a3'};
for row = 1:4
    key = keys{row};
    level = key(2);
    A = models.([prefix key]);
    x = models.([prefix level 'x'])/unit;
    y = models.([prefix level 'y'])/unit;
    z = models.([prefix level 'z'])/unit;
    assert(isequal(size(A),[numel(z) numel(x) numel(y)]), ...
        'Model dimensions do not agree with the (z,x,y) coordinates.');
    spacing = x(2)-x(1);
    top = 21+(row-1)*149;
    if row>1
        line(page,[0 596],[1 1]*(top-5),'Color',[0.87 0.87 0.87]);
    end
    labels(page,top,row,level,field);
    if field
        % M is arranged as depth, north, east in both examples.
        M = permute(A,[1 3 2]);
        [~,iz] = min(abs(z-1.0625));
        % This section uses the nearest column. Figure 14 interpolates to exactly 555 km easting.
        [~,ie] = min(abs(x-555));
        model_voxels(page,M,[24 top+13 187 103],spacing,-1.5,limits,true);
        h = model_map(fig,[260 top+4 56 112],x,y,squeeze(M(iz,:,:)), ...
            limits,550:5:560,4392:6:4416,'Easting (km)','Northing (km)',false,8.5);
        line(h,[555 555],h.YLim,'LineStyle','--','Color','k','LineWidth',0.65);
        % A 26 km by 7 km section is displayed with vertical exaggeration 1.8.
        model_map(fig,[378 top+13 208 100.8],y,z,M(:,:,ie),limits, ...
            [4392 4397 4402 4407 4412 4416],-1:5,'Northing (km)','Depth (km)',true,8.6);
    else
        north = x(abs(x)<360);
        east = y(abs(y)<360);
        depth = z(z<420);
        M = A(z<420,abs(x)<360,abs(y)<360);
        [~,iz] = min(abs(depth-101.25));
        [~,ie] = min(abs(east-153.75));
        model_voxels(page,M,[25 top+14 173 109],spacing,0,limits,false);
        ticks = -300:150:300;
        h = model_map(fig,[236 top+4 112 112],east,north,squeeze(M(iz,:,:)), ...
            limits,ticks,ticks,'y (m)','x (m)',false,8.6);
        v = model_map(fig,[408 top+18 174 101.5],north,depth,M(:,:,ie), ...
            limits,ticks,0:100:400,'x (m)','z (m)',true,8.6);
        for k = 1:size(bodies,1)
            b = bodies(k,:);
            rectangle(h,'Position',[b(3) b(1) b(4)-b(3) b(2)-b(1)],'LineWidth',0.8);
            if b(3)<=east(ie) && east(ie)<=b(4)
                rectangle(v,'Position',[b(1) b(5) b(2)-b(1) b(6)-b(5)],'LineWidth',0.8);
            end
        end
    end
end
line(page,[0 596],[617 617],'Color',[0.87 0.87 0.87]);
model_bar(fig,[18 625 183 9],jet(256),ticks3d,'3D magnetization (A/m)',9.5);
model_bar(fig,[249 625 325 9],parula(256),ticks2d,'Magnetization on sections (A/m)',9.5);
end

function labels(page,top,row,level,field)
letter = 'a'+(row-1)*3;
if row<4
    name = 'CMG';
    pos = 53;
else
    name = 'Conventional';
    pos = 96;
end
if field
    anchors = [201 341];
else
    anchors = [187 383];
end
text(page,1,top+6,sprintf('(%c)   %s',letter,name),'FontWeight','bold','FontSize',10);
text(page,pos,top+6,['$\mathcal{M}^{' level '}$'],'Interpreter','latex','FontSize',11);
for k = 1:2
    text(page,anchors(k),top+6,sprintf('(%c)',letter+k),'FontWeight','bold','FontSize',10);
end
end
