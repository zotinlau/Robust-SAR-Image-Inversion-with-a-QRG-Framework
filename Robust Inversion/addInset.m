function addInset(ax_main, img, zoom_region, scale)

    pos = get(ax_main, 'Position');

    w = pos(3)*scale;
    h = pos(4)*scale;

    x = pos(1) + pos(3) - w - 0.003;
    y = pos(2) + 0.003;

    ax = axes('Position', [x y w h]);

    sub = img(zoom_region(3):zoom_region(4), ...
              zoom_region(1):zoom_region(2), :);

    imshow(sub);

    box on;
    set(ax, 'LineWidth', 1.2, 'Color','w');

    uistack(ax, 'top');
end