function plotpresolve(cbco_table, presolved_cbco_table, zones, idx)

    % metszethez tartozó zónák meghatározása
    other = find(~ismember(1:numel(zones),idx));
    balance = other(2);

    % teljes CBCO
    A = cbco_table{:, "z2sPTDF_" + zones};
    b = cbco_table.RAM;
    A2 = A(:,idx) - A(:,balance);

    % presolved CBCO
    Ap = presolved_cbco_table{:, "z2sPTDF_" + zones};
    bp = presolved_cbco_table.RAM;
    Ap2 = Ap(:,idx) - Ap(:,balance);

    % megmaradó és redundáns CBCO-k
    remained = ismember(cbco_table,presolved_cbco_table);

    % domain csúcspontjainak meghatározása
    V = lcon2vert(Ap2,bp,[],[]);
    k = convhull(V);
    P = polyshape(V(k,:));

    % Tengelyhatárok meghatározása
    xmin = min(V(:,1));
    xmax = max(V(:,1));
    ymin = min(V(:,2));
    ymax = max(V(:,2));

    dx = 0.3 * (xmax-xmin);
    dy = 0.3 * (ymax-ymin);
    limits = [xmin-dx xmax+dx ymin-dy ymax+dy];


    figure
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact')

    % teljes CBCO ábrázolása
    ax1 = nexttile;
    hold on

    % redundáns korlátok
    for i = find(~remained)'
        if any(A2(i,:) ~= 0)
            fimplicit(@(x,y) A2(i,1)*x + A2(i,2)*y - b(i), limits,'Color', ...
                [0.75 0.75 0.75],'LineWidth',0.5);
        end
    end

    % megmaradó korlátok
    for i = find(remained)'
        if any(A2(i,:) ~= 0)
            fimplicit(@(x,y) A2(i,1)*x + A2(i,2)*y - b(i), limits,'Color', ...
                [0.2 0.5 0.8],'LineWidth',1);
        end
    end

    plot(P,'FaceColor',[0.2 0.5 0.8],'FaceAlpha',0.15, 'EdgeColor',[0.2 0.5 0.8], ...
        'LineWidth',2);

    xline(0,'k:');
    yline(0,'k:');
    title("Teljes")
    xlabel("NP_" + zones(idx(1)) + " [MW]")
    ylabel("NP_" + zones(idx(2)) + " [MW]")

    axis equal
    axis(limits)
    grid on
    hold off

    % presolved ábrázolása
    ax2 = nexttile;
    hold on

    % Megmaradó korlátok
    for i = 1:height(presolved_cbco_table)
        if any(Ap2(i,:) ~= 0)
            fimplicit(@(x,y) Ap2(i,1)*x + Ap2(i,2)*y - bp(i), ...
                limits,'Color',[0.2 0.5 0.8],'LineWidth',1);
        end
    end

    plot(P,'FaceColor',[0.2 0.5 0.8],'FaceAlpha',0.15, 'EdgeColor',[0.2 0.5 0.8], ...
        'LineWidth',2);

    xline(0,'k:');
    yline(0,'k:');
    title("Presolved")
    xlabel("NP_" + zones(idx(1)) + " [MW]")
    ylabel("NP_" + zones(idx(2)) + " [MW]")

    axis equal
    axis(limits)
    grid on
    hold off


    
    linkaxes([ax1 ax2],'xy')

end