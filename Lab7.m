%% EE111 Lab 7 - Part 3: h[n] and 20*log10|H(e^jw)| for theta = 0
% h[n] = r^n * sin(w0*n) * u[n]   (theta = 0)
% H(z) = r*sin(w0)*z^-1 / (1 - 2r*cos(w0)*z^-1 + r^2*z^-2)

clear; clc; close all;

%  Parameter grid: several values of r and w0
r_vals  = [0.5, 0.9, 0.99];                        % r not close, close, very close to 1
w0_vals = [pi/6, pi/3, pi/2, 2*pi/3, 5*pi/6];     % w0 in (0,pi)

n   = 0:79;                   % time index for h[n]
w   = linspace(0, pi, 1024); % frequency axis  0 < w < pi

%  Helper: evaluate H(e^jw) with theta = 0 directly from formula (2)
%  H(e^jw) = r*sin(w0)*e^{-jw} / (1 - 2r*cos(w0)*e^{-jw} + r^2*e^{-j2w})
H_func = @(r, w0, w) ...
    ( r*sin(w0)*exp(-1j*w) ) ./ ...
    ( 1 - 2*r*cos(w0)*exp(-1j*w) + r^2*exp(-1j*2*w) );

%  FIGURE 1 — Effect of r  (fix w0 = pi/3, vary r)
w0_fixed = pi/3;
figure('Name','Effect of r  (w0 = pi/3)','NumberTitle','off', ...
       'Position',[100 100 1200 700]);

for k = 1:length(r_vals)
    r = r_vals(k);

    % --- impulse response (theta=0) ---
    hn = r.^n .* sin(w0_fixed*n);   % u[n] implicit (n>=0)

    % --- frequency response magnitude in dB ---
    Hw  = H_func(r, w0_fixed, w);
    HdB = 20*log10(abs(Hw));

    % --- h[n] subplot ---
    subplot(length(r_vals), 2, 2*k-1);
    stem(n, hn, 'filled', 'MarkerSize', 3);
    title(sprintf('h[n],  r = %.2f,  \\omega_0 = \\pi/3', r), 'FontSize', 11);
    xlabel('n'); ylabel('h[n]');
    grid on; xlim([0 max(n)]);

    % --- magnitude spectrum subplot ---
    subplot(length(r_vals), 2, 2*k);
    plot(w/pi, HdB, 'LineWidth', 1.5);
    title(sprintf('20log_{10}|H(e^{j\\omega})|,  r = %.2f,  \\omega_0 = \\pi/3', r), ...
          'FontSize', 11);
    xlabel('\omega / \pi'); ylabel('dB');
    xlim([0 1]); grid on;
    xline(w0_fixed/pi, 'r--', '\omega_0', 'LabelVerticalAlignment','bottom');
end
sgtitle('Effect of r on h[n] and |H(e^{j\omega})| (fixed \omega_0 = \pi/3)', ...
        'FontSize', 13, 'FontWeight', 'bold');

%  FIGURE 2 — Effect of w0  (fix r = 0.9, vary w0)
r_fixed = 0.9;
w0_labels = {'\pi/6','\pi/3','\pi/2','2\pi/3','5\pi/6'};

figure('Name','Effect of w0  (r = 0.9)','NumberTitle','off', ...
       'Position',[150 80 1200 900]);

for k = 1:length(w0_vals)
    w0 = w0_vals(k);

    hn  = r_fixed.^n .* sin(w0*n);
    Hw  = H_func(r_fixed, w0, w);
    HdB = 20*log10(abs(Hw));

    subplot(length(w0_vals), 2, 2*k-1);
    stem(n, hn, 'filled', 'MarkerSize', 3);
    title(sprintf('h[n],  r = 0.9,  \\omega_0 = %s', w0_labels{k}), 'FontSize',10);
    xlabel('n'); ylabel('h[n]'); grid on; xlim([0 max(n)]);

    subplot(length(w0_vals), 2, 2*k);
    plot(w/pi, HdB, 'LineWidth', 1.5, 'Color', [0.85 0.33 0.10]);
    title(sprintf('20log_{10}|H(e^{j\\omega})|,  r = 0.9,  \\omega_0 = %s', ...
          w0_labels{k}), 'FontSize', 10);
    xlabel('\omega / \pi'); ylabel('dB');
    xlim([0 1]); grid on;
    xline(w0/pi, 'b--', ['\omega_0=' w0_labels{k}], ...
          'LabelVerticalAlignment','bottom');
end
sgtitle('Effect of \omega_0 on h[n] and |H(e^{j\omega})| (fixed r = 0.9)', ...
        'FontSize', 13, 'FontWeight', 'bold');


%  FIGURE 3 — Pole-zero map for each (r, w0) combination
figure('Name','Pole-Zero Maps','NumberTitle','off', ...
       'Position',[200 60 1100 700]);
theta_circle = linspace(0, 2*pi, 300);
plot_idx = 0;

for i = 1:length(r_vals)
    for j = 1:3   % show first 3 w0 values to keep layout clean
        plot_idx = plot_idx + 1;
        r  = r_vals(i);
        w0 = w0_vals(j);

        % poles: z = r*e^{+/-jw0},  zeros: z=0 (double for theta=0, one zero at z=0)
        poles = [r*exp(1j*w0), r*exp(-1j*w0)];
        zero  = 0;   % numerator = r*sin(w0)*z^{-1}  => one zero at origin

        subplot(length(r_vals), 3, plot_idx);
        hold on;
        % unit circle
        plot(cos(theta_circle), sin(theta_circle), 'k--', 'LineWidth', 0.8);
        % poles
        plot(real(poles), imag(poles), 'rx', 'MarkerSize', 10, 'LineWidth', 2);
        % zero
        plot(real(zero),  imag(zero),  'bo', 'MarkerSize', 8,  'LineWidth', 2);
        axis equal; grid on; xlim([-1.4 1.4]); ylim([-1.4 1.4]);
        xlabel('Re'); ylabel('Im');
        title(sprintf('r=%.2f, \\omega_0=\\pi/%.0f', r, pi/w0_vals(j)), 'FontSize',9);
        hold off;
    end
end
sgtitle('Pole-Zero Maps', 'FontSize', 13, 'FontWeight', 'bold');


%  FIGURE 4 — Overlay: sharper peak as r -> 1  (fixed w0 = pi/3)

r_fine  = [0.5, 0.7, 0.9, 0.95, 0.99];
w0_fixed = pi/3;
colors   = lines(length(r_fine));

figure('Name','Peak Sharpening as r->1','NumberTitle','off', ...
       'Position',[250 200 700 420]);
hold on;
for k = 1:length(r_fine)
    r   = r_fine(k);
    Hw  = H_func(r, w0_fixed, w);
    HdB = 20*log10(abs(Hw));
    plot(w/pi, HdB, 'LineWidth', 1.8, 'Color', colors(k,:), ...
         'DisplayName', sprintf('r = %.2f', r));
end
xline(w0_fixed/pi, 'k--', '\omega_0 = \pi/3', 'LabelVerticalAlignment','bottom');
legend('Location','southwest'); grid on;
xlabel('\omega / \pi'); ylabel('20 log_{10} |H(e^{j\omega})| (dB)');
title('Peak Sharpening as r \rightarrow 1  (\omega_0 = \pi/3)', 'FontSize', 12);
xlim([0 1]);
hold off;