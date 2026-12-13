function plotredispatch(G, Edge_table, node_exp_mop, node_exp_rd, ...
    n2sPTDF, LODF, Fmax, CB, CO, color_edges, dp, case_id)

    figure
    tiledlayout(1,2,'TileSpacing','none','Padding','compact')
    titles = ["Redispatch előtt", "Redispatch után"];

    % csomóponti egyenlegek
    node_exp = [node_exp_mop, node_exp_rd];

    cb_id = find(Edge_table.Name == CB);
    co_id = find(Edge_table.Name == CO);

    % áramlások
    f = n2sPTDF * node_exp;

    % áramlások kontingencia esetén
    if CO ~= "BaseCase"
        f = f + LODF(:,co_id) * f(co_id,:);
        f(co_id,:) = 0;
    end

    [~,loc] = ismember(G.Edges.Name,Edge_table.Name);

    % előtti és utáni állapot
    for j = 1:2

        ax(j) = nexttile;
        G_plot = G;
        G_plot.Edges.Flow = f(loc,j);
        G_plot = flipedge(G_plot,find(G_plot.Edges.Flow < 0));

        % százalékos terheltség
        loading = 100 * abs(G_plot.Edges.Flow) / Fmax;

        nodelabel = G_plot.Nodes.Name;
        edgelabel = G_plot.Edges.Name + ": " + compose('%.1f MW',abs(G_plot.Edges.Flow));


        cb_idx = find(G_plot.Edges.Name == CB);
        co_idx = find(G_plot.Edges.Name == CO);

        if CO ~= "BaseCase"
            edgelabel(co_idx) = CO + ": kiesett";
        end

        p_ = plot(ax(j),G_plot,'NodeLabel',nodelabel,'EdgeLabel',edgelabel);

        % csomópontok koordinátái
        p_.XData = 2 * [0.0; 0.0; 0.0; 0.0; 2.6; 3.4; 3.4; 4.7;
            5.1; 7.5; 9.7; 9.7; 6.3; 6.2; 9.4];

        p_.YData = 2 * [7.5; 5.2; 2.7; 0.4; 5.1; 3.0; 0.6; 7.6;
            5.0; 5.5; 7.2; 3.3; 2.6; 0.6; 0.7];
        p_.MarkerSize = 10;
        p_.NodeFontSize = 10;
        p_.NodeFontWeight = 'bold';
        p_.EdgeFontSize = 10;
        p_.ArrowSize = 10;
        p_.ArrowPosition = 0.6;
        % p_.EdgeColor = [0.4 0.4 0.4];
        p_.LineWidth = 1;

        % Csomópontok színezése zónák szerint
        highlight(p_,G_plot.Nodes.Zone == "A",'NodeColor','red');
        highlight(p_,G_plot.Nodes.Zone == "B",'NodeColor','green');
        highlight(p_,G_plot.Nodes.Zone == "C",'NodeColor','blue');
        highlight(p_,G_plot.Nodes.Zone == "D",'NodeColor','magenta');

        % vezetékszínezés
        if color_edges

            % redispatch előtti állapot
            [~,idx] = ismember(G_plot.Edges.Name,Edge_table.Name);
            loading_before = 100 * abs(f(idx,1)) / Fmax;

            % túlterhelt vezetékek
            overloaded = loading > 90;

            if any(overloaded)
                highlight(p_,'Edges',find(overloaded), 'EdgeColor','red','LineWidth',4);
            end

            % redispatch által helyreállított vezeték
            if j == 2
                restored = loading_before > 90 & loading <= 90;

                if any(restored)
                    highlight(p_,'Edges',find(restored), 'EdgeColor',[0 0.65 0],'LineWidth',4);
                end
            end

        end

        % kiesett vezeték jelölése
        if CO ~= "BaseCase"
            highlight(p_,'Edges',co_idx,'EdgeColor',[0.3 0.3 0.3], 'LineWidth',1.5);
            line_style = repmat("-",height(G_plot.Edges),1);
            line_style(co_idx) = "--";
            p_.LineStyle = line_style;
        end


        x = p_.XData(:);
        y = p_.YData(:);
        hold(ax(j),'on')

        % nyilak a második ábrához
        if j == 2

            % részt vevő csomópontok
            active = find(dp ~= 0);

            % nyilak standard elhelyezése
            dx = -0.6 * ones(height(G.Nodes),1);
            dy = zeros(height(G.Nodes),1);
            arrow_length = 1.2;

            % egyéni eltolás
            dx(G.Nodes.Name == "B3") = 0;
            dy(G.Nodes.Name == "B3") = 1.4;
            dx(G.Nodes.Name == "D1") = 1.5;

            dx(G.Nodes.Name == "D3") = 0;
            dy(G.Nodes.Name == "D3") = 1.2;

            % redispatchértékek feltüntetése
            for i = active'

                % nyílszín irányszerint
                if dp(i) > 0
                    color = [0 0.6 0];
                else
                    color = [1 0 0];
                end

                direction = sign(dp(i));
                x_arrow = x(i) + dx(i);
                y_arrow = y(i) + dy(i);

                % nyíl kirajzolás
                quiver(ax(j),x_arrow,y_arrow-direction*arrow_length/2, ...
                    0,direction*arrow_length,0,'Color',color, ...
                    'LineWidth',2,'MaxHeadSize',0.8);

                if dx(i) < 0
                    x_text = x_arrow - 0.2;
                    alignment = 'right';
                else
                    x_text = x_arrow + 0.2;
                    alignment = 'left';
                end

                % redispatchérték feltüntetése
                text(ax(j),x_text,y_arrow,compose('%+.1f MW',dp(i)), ...
                    'Color',color,'FontSize',9,'FontWeight','bold', ...
                    'HorizontalAlignment',alignment, ...
                    'VerticalAlignment','middle');

            end
        end

        % kritikus vezeték áramlása és terheltsége a címhez
        cb_flow = abs(f(cb_id,j));
        cb_loading = 100 * cb_flow / Fmax;



        title(ax(j),titles(j) + newline + CB + ": " + ...
            compose('%.1f MW (%.1f%%)',cb_flow,cb_loading))

        axis(ax(j),'equal')
        xlim(ax(j),[min(x)-3 max(x)+3])
        ylim(ax(j),[min(y)-2 max(y)+2])
        axis(ax(j),'off')
        hold(ax(j),'off')

    end


    linkaxes(ax,'xy')

    % +1 ábra
    fig_rd = figure;
    ax_rd = copyobj(ax(2),fig_rd);

end