A = readmatrix("dataForPlotting.xlsx");

z1 = A(:,1);
CC1 = A(:,2);
CD1 = A(:,3);
vC1 = A(:,4);
vD1 = A(:,5);
i1 = A(:,6);

z2 = A(:,7);
CC2 = A(:,8);
CD2 = A(:,9);
vC2 = A(:,10);
vD2 = A(:,11);
i2 = A(:,12);

% figure 
% set(gcf,'Units','centimeters', 'Position',[2 2 25 8*25/18])
% subplot(1,2,1)
% plot(z1, CC1/10^4, 'LineWidth', 2)
% hold on
% plot(z2, CC2/10^4, 'LineWidth', 2)
% hold off
% xlabel('Membrane Length (m)', 'FontSize', 16)
% ylabel('C_C (wt% N)', 'FontSize', 16)
% legend('2.5 wt% N', '3.3 wt% N', 'Location','southeast')
% set(gca, 'FontSize', 16)
% grid on
% 
% % Bottom subplot: dilute
% subplot(1,2,2)
% plot(z1, CD1/10^4, 'LineWidth', 2)
% hold on
% plot(z2, CD2/10^4, 'LineWidth', 2)
% hold off
% xlabel('Membrane Length (m)', 'FontSize', 16)
% ylabel('C_D (wt% N)', 'FontSize', 16)
% legend('2.5 wt% N', '3.3 wt% N')
% set(gca, 'FontSize', 16)
% grid on

% set(gcf,'PaperPositionMode', 'auto')
% print(gcf,'-depsc2','-painters','-loose','25and33wtN.eps')

figure 
set(gcf,'Units','centimeters', 'Position',[2 2 25 8*25/18])
subplot(1,2,1)
plot(z1, vC1, 'LineWidth', 2)
hold on
plot(z2, vC2, 'LineWidth', 2)
hold off
xlabel('Membrane Length (m)', 'FontSize', 16)
ylabel('v_C (L/day)', 'FontSize', 16)
legend('2.5 wt% N', '3.3 wt% N', 'Location','southeast')
set(gca, 'FontSize', 16)
grid on

% Bottom subplot: dilute
subplot(1,2,2)
plot(z1, i1, 'LineWidth', 2)
hold on
plot(z2, i2, 'LineWidth', 2)
hold off
xlabel('Membrane Length (m)', 'FontSize', 16)
ylabel('i (A/m^2)', 'FontSize', 16)
legend('2.5 wt% N', '3.3 wt% N')
set(gca, 'FontSize', 16)
grid on

set(gcf,'PaperPositionMode', 'auto')
print(gcf,'-depsc2','-painters','-loose','25and33wtNFlowCurrDens.eps')