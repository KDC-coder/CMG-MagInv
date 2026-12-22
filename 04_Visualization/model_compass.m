function model_compass(page,origin,vectors,labels)
%MODEL_COMPASS Indicate the horizontal directions in a projected view.
for k = 1:2
    d = vectors(k,:);
    tip = origin+d;
    wing = 0.07*[d(2) -d(1)];
    v = [origin;tip;tip-0.18*d+wing;tip;tip-0.18*d-wing];
    line(page,v(:,1),v(:,2),'Color','k','LineWidth',0.7);
    text(page,tip(1)+3,tip(2)+1,labels(k),'FontWeight','bold','FontSize',8.8);
end
end
