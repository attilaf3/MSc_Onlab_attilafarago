function P = plotdomain(cbco_table, zones, idx)

    figure
    hold on

    % CBCO-korlátok
    A = cbco_table{:, "z2sPTDF_" + zones};
    b = cbco_table.RAM;
    b0 = cbco_table.RAM0;

    % Nem ábrázolt zónák
    other = setdiff(1:numel(zones),idx);
    balance = other(2);

    % Kétdimenziós metszet meghatározása
    A2 = A(:,idx) - A(:,balance);

    % AMR alkalmazása utáni domain
    V = lcon2vert(A2,b,[],[]);
    k = convhull(V);
    P = polyshape(V(k,:));

    % AMR alkalmazása előtti domain
    V0 = lcon2vert(A2,b0,[],[]);
    k0 = convhull(V0);
    P0 = polyshape(V0(k0,:));

    % AMR-rel hozzáadott tartomány
    P_amr = subtract(P,P0);

    % Ábrázolási határok meghatározása
    dx = max(V(:,1)) - min(V(:,1));
    dy = max(V(:,2)) - min(V(:,2));

    limits = [min(V(:,1))-0.25*dx, max(V(:,1))+0.25*dx, ...
              min(V(:,2))-0.25*dy, max(V(:,2))+0.25*dy];

    % Határoló CBCO-k meghatározása
    active = abs(A2 * V' - b) < 1e-6;
    bounding = sum(active,2) >= 2;

    % Nem határoló CBCO-k ábrázolása
    for i = find(~bounding)'

        if any(A2(i,:) ~= 0)

            fimplicit(@(x,y) A2(i,1)*x + A2(i,2)*y - b(i), ...
                limits,'Color',[0.8 0.8 0.8], ...
                'LineWidth',0.5,'HandleVisibility','off');

        end
    end

    % Nem határoló CBCO-k jelmagyarázata
    plot(NaN,NaN,'Color',[0.8 0.8 0.8],'LineWidth',1, ...
        'DisplayName','Nem határoló korlátok');

    % AMR alkalmazása előtti domain ábrázolása
    plot(P0,'FaceColor',[0.2 0.5 0.8],'FaceAlpha',0.15, ...
        'EdgeColor',[0.2 0.5 0.8],'LineWidth',1.5, ...
        'DisplayName','AMR nélküli térrész');

        % AMR-rel hozzáadott tartomány ábrázolása
    plot(P_amr,'FaceColor',[0.9 0.3 0.3],'FaceAlpha',0.07, ...
        'EdgeColor',[0.85 0.35 0.35],'LineWidth',1.2, ...
        'DisplayName','AMR-rel bővített térrész');

    % Sraffozás
    spacing = 20;

    xmin = limits(1);
    xmax = limits(2);
    ymin = limits(3);
    ymax = limits(4);

    for c = (ymin-xmax):spacing:(ymax-xmin)

        % 45 fokos egyenes
        line_xy = [xmin, xmin+c;
                   xmax, xmax+c];

        % Egyenes AMR-tartományon belüli szakaszai
        inside = intersect(P_amr,line_xy);

        if ~isempty(inside)
            plot(inside(:,1),inside(:,2), ...
                'Color',[0.9 0.45 0.45],'LineWidth',0.5, ...
                'HandleVisibility','off');
        end

    end
    % Tengelyek és megjelenítési beállítások
    xline(0,'k:','HandleVisibility','off');
    yline(0,'k:','HandleVisibility','off');

    xlabel("NP_" + zones(idx(1)) + " [MW]");
    ylabel("NP_" + zones(idx(2)) + " [MW]");

    axis equal
    axis(limits)
    grid on
    legend('Location','best')
    hold off

end