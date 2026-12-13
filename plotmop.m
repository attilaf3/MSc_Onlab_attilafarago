function P = plotmop(cbco_table, zones, idx, ref_net_pos, radius, mop)

    figure
    hold on

    % korlátok
    A = cbco_table{:, "z2sPTDF_" + zones};
    b = cbco_table.RAM;
    b0 = cbco_table.RAM0;

    Aeq = ones(1,numel(zones));
    beq = 0;

    % amr-rel bővített domain csúcspontjai
    V = lcon2vert(A,b,Aeq,beq);

    % csúcspontok vetítése a kiválasztott tengelyekre
    V2 = unique(round(V(:,idx),8),'rows');
    k = convhull(V2);
    P = polyshape(V2(k(1:end-1),:));

    % amr nélküi domain csúcspontjai
    V0 = lcon2vert(A,b0,Aeq,beq);

    % csúcspontok vetítése a kiválasztott tengelyekre
    V02 = unique(round(V0(:,idx),8),'rows');
    k0 = convhull(V02);
    P0 = polyshape(V02(k0(1:end-1),:));

    % amr-es térrész
    P_amr = subtract(P,P0);

    % amr nélküli domain
    plot(P0,'FaceColor',[0.2 0.5 0.8],'FaceAlpha',0.15, 'EdgeColor', ...
        [0.2 0.5 0.8],'LineWidth',1.5, 'DisplayName','AMR nélküli tartomány');

    % AMR-rel hozzáadott tartomány ábrázolása
    plot(P_amr,'FaceColor',[0.9 0.3 0.3],'FaceAlpha',0.07, 'EdgeColor', ...
        [0.85 0.35 0.35],'LineWidth',1.2, 'DisplayName','AMR-rel bővített tartomány');

    % sraffozás (AI)
    spacing = 20;
    xmin = min(V2(:,1));
    xmax = max(V2(:,1));
    ymin = min(V2(:,2));
    ymax = max(V2(:,2));

    for c = (ymin-xmax):spacing:(ymax-xmin)

        % 45 fokos egyenes
        line_xy = [xmin, xmin+c;
                   xmax, xmax+c];

        % Egyenes AMR-tartományon belüli szakaszai
        inside = intersect(P_amr,line_xy);

        if ~isempty(inside)
            plot(inside(:,1),inside(:,2), 'Color',[0.9 0.45 0.45], ...
                'LineWidth', 0.5, 'HandleVisibility','off');
        end

    end

    % NPref ábrázolása
    scatter(ref_net_pos(idx(1)),ref_net_pos(idx(2)), ...
        60,'k','filled','DisplayName','Előrejelzett NP');

    % NPref környezete
    Q = [1.5 0.5; 0.5 1.5];
    t = linspace(0,2*pi,300);

    S = radius * (chol(Q)\[cos(t);sin(t)]) + ref_net_pos(idx);

    plot(S(1,:),S(2,:),'--','Color',[1 0.5 0], 'LineWidth',1.5, ...
        'DisplayName','150MW-os környezet');

    % MOP-ok ábrázolása
    scatter(mop(idx(1),:),mop(idx(2),:),40, 'red','filled','DisplayName','MOP');

    % Tengelyek és megjelenítési beállítások
    xline(0,'k:','HandleVisibility','off');
    yline(0,'k:','HandleVisibility','off');
    xlabel("NP_" + zones(idx(1)) + " [MW]");
    ylabel("NP_" + zones(idx(2)) + " [MW]");

    axis equal
    grid on
    legend('Location','best')
    hold off

end