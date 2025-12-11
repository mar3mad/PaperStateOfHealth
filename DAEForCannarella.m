%% Create figure
run('C:\Users\mar3m\OneDrive\Documents\MATLAB\startup.m')
%% Battery SOH Model Implementation
clear; clc;
format long

% Define parameters
tc = 10.4;  % Cell thickness
k_init_array = [3.2, 16.0, 3.2, 16.0, 0.55, 18.6, 9.6, 9.6, 9.6];  % Initial stiffness array
P_init_array = 1e-03 * [25, 25, 65, 65, 45, 45, 16.7, 73.3, 45];  % Initial pressure array
E1 = 11;  % Elastic modulus 1
E3 = 7e+03;  % Elastic modulus 3
q1 = 1.1e-4;  % Wear rate parameter 1
q3 = 1.3e-4;  % Wear rate parameter 3
q4 = 1.1e-3;  % Wear rate parameter 4
q5 = 0.075;  % Irreversible strain parameter
qrev = 1.05;  % Reversible strain parameter
delta_e_rev_0 = 0.0188;  % Initial reversible strain amplitude
num_cycles = 1500;  % Number of cycles to simulate
step = 1;  % Number of steps
steps_per_half_cycle = 3;

ec_init_array = zeros(1,length(k_init_array));
for i=1:length(k_init_array)
    fun = @(x) P_init_array(i) - 11*x - 2e+04*x^3;
    x0 = 0;
    solution_init = fzero(fun, x0);
    ec_init_array(i) = solution_init;
end

ec_0_array = zeros(1,length(ec_init_array));
P_0_array = zeros(1,length(ec_init_array));
for i=1:length(ec_init_array)
    fun = @(x) [-k_init_array(i)*tc*(ec_init_array(i)-x(1)) + x(2);
        x(2)-11*(x(1)+ delta_e_rev_0) - 2e+04*(x(1)+ delta_e_rev_0)^3];
    x0 = [0;0];

    options = optimoptions('fsolve', 'Display', 'none');  % Suppress display output
    solution = fsolve(fun, x0, options);
    ec_0_array(i) = solution(1);
    P_0_array(i) = solution(2);
end
figure;


F = ode;
for i=1:1

    % Calculate initial compression strain
    ec_init = fzero(@(x) P_init_array(i) - E1 * x - E3 * x.^3, 0);
    fprintf('ec_init: %f\n', ec_init);

    [solution, ~, exitflag] = fsolve(@(x) [x(2) + k_init_array(i) * tc * (x(1) - ec_init);
        x(2) - E1 * (x(1) + delta_e_rev_0) - E3 * (x(1) + delta_e_rev_0).^3], [0; 0], optimoptions('fsolve', 'Display', 'none'));

    ec_0 = solution(1);
    P_0 = solution(2);

    % e_m = ec_0 + delta_e_rev_0;
    k = k_init_array(i);

    % fprintf('ec_0: %f, P_0: %f\n', ec_0, P_0);

    % Initialize state variables
    w = 0;  % Wear
    P = 0.92;  % Pressure 
    ec = 0.015;  % Calc strain
    Eirr = 0;  % Irreversible strain
    delta_rev = 0.023;  % Reversible strain amplitude
    Et = E1 + 2.1e+04*(ec + delta_rev)^2;  % Initial tangent modulus
    delta_P = Et*delta_rev;
    Pmin = P - delta_P;
    delta_e_c = 0;
    delta_e_m = 0;
    e_m = ec + Eirr + delta_rev;

    F = ode;
    F.InitialValue = [w, delta_P, delta_rev, P, e_m, Eirr, ec, Et, delta_e_c, delta_e_m, Pmin]; 

    F.ODEFcn = @(t,y) [q1 + q3 * y(2) - q4 * y(1);
    y(2) - (y(3) * y(8));
    y(3) - delta_e_rev_0 * (1 - qrev * y(1));
    y(4) - E1 * y(5) - E3* y(5)^3;
    y(5) - y(7) - y(6) - y(3);
    y(6) - q5*y(1);
    y(7) - ec;
    y(8) - E1 - 2.1e+04*y(5)^2;
    y(9) - 0;
    y(10) - y(9) + y(3);
    conditionalEquation(y)];

    F.MassMatrix = odeMassMatrix(MassMatrix=[1 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; ...
        0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0; ...
        0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 0 0 0 0 0 0 0]);
    F.RelativeTolerance=1e-07;
    F.AbsoluteTolerance=1e-07;
    S = solve(F, 0, num_cycles);
    F;

    w = S.Solution(1,:);
    delta_P = S.Solution(2,:);
    delta_rev = S.Solution(3,:)
    P = S.Solution(4,:);
    e_m = S.Solution(5,:);
    Eirr = S.Solution(6,:);
    e_c = S.Solution(7,:);
    Et = S.Solution(8,:);
    delta_e_c = S.Solution(9,:);
    delta_e_m = S.Solution(10,:);
    Pmin = S.Solution(11,:);

    cycles = S.Time;
    SOH = 1 - w;

    %% Plot
    figure;

    % Input data from Deich et al
    % Load the data from the file
    dataSOH = load('dat files/dataCannarellaSOH.dat'); % Replace 'datafour.dat' with your actual file name

    % Extract x and y values from the loaded data
    x_SOH = dataSOH(:, 1); % First column as x-values
    y_SOH = dataSOH(:, 2); % Second column as y-values

    % Plot the first data set
    h1 = plot(x_SOH, y_SOH, 'k-', 'LineWidth', 3.5); % Plot with blue solid line
    hold on % Hold on to add more plots to the same figure

    % Plot the second data set (replace 'cycles' and 'SOH' with your actual variables)
    h2 = plot(cycles, SOH, 'r--', 'LineWidth', 3.5); % Plot with red dashed line
    pbaspect([4 3 1])
    %Aspect ratio

    % Set axis limits
    xlim([0 num_cycles]); % Set x-axis limits
    ylim([0 1.2]); % Set y-axis limits

    % Add plot labels and title
    % title('Cannarella');
    % xlabel('Cycles','fontsize',12);
    % ylabel('SOH','fontsize',12, 'interpreter', 'tex');
    % text(-0.15, 1.11, '(a)', 'Units', 'normalized', ...
    % 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    % 'FontSize', 22, 'FontWeight', 'bold');
     legend([h1, h2], 'Cannarella et al. 2014', 'Prediction', 'FontName','Times New Roman', 'Location', 'northeast');



    % Add a legend for clarity
    %legend('Cannarella et al. (2014)', 'Prediction','FontName','Helvetica','FontSize',12);
    %set(gca,'FontName','Helvetica','FontSize',12);

    % Release hold
    hold off;

    figure;
    % Input data from Deich et al

    % Load the data from the file
    dataP = load('dat files/dataCannarellaP.dat'); % Replace 'datafour.dat' with your actual file name

    % Extract x and y values from the loaded data
    x_P = dataP(:, 1); % First column as x-values
    y_P = dataP(:, 2); % Second column as y-values
    %Aspect ratio
    % Plot the first data set
    h3 = plot(x_P, y_P, 'k-', 'LineWidth', 3.5); % Plot with blue solid line
    hold on % Hold on to add more plots to the same figure

    % Plot the second data set (replace 'cycles' and 'SOH' with your actual variables)
    h4 = plot(cycles, P, 'r--', 'LineWidth', 3.5); % Plot with red dashed line
        pbaspect([4 3 1])
    % Set axis limits
    xlim([0 num_cycles]); % Set x-axis limits
    ylim([0 1.7]); % Set y-axis limits

    % Add plot labels and title
    % title('Cannarella');
    % xlabel('Cycles','fontsize',12);
    % ylabel('P [MPa]','fontsize',12, 'interpreter', 'tex');
    % text(-0.15, 1.11, '(b)', 'Units', 'normalized', ...
    % 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
    % 'FontSize', 22, 'FontWeight', 'bold');

    legend([h3, h4], 'Cannarella et al. 2014', 'Prediction', 'FontName','Times New Roman', 'Location', 'northeast');


    % Add a legend for clarity
    %legend('Cannarella et al. (2014)', 'Prediction','FontName','Helvetica','FontSize',12);
    % legend.Position(2) = legend.Position(2) - 0.5;
    %set(gca,'FontName','Helvetica','FontSize',12);

    % subplot(3, 4, 1);
    % plot(cycles, SOH);
    % title('SOH(cycles)');
    % xlabel('Cycle Number');
    % ylabel('SOH');
    % hold on
    % 
    % subplot(3, 4, 2);
    % plot(cycles, delta_P);
    % title('delta_P(cycles)');
    % xlabel('Cycle Number');
    % ylabel('delta_P');
    % hold on
    % 
    % subplot(3, 4, 3);
    % plot(cycles, delta_rev);
    % title('delta_rev(cycles)');
    % xlabel('Cycle Number');
    % ylabel('delta_rev');
    % hold on
    % 
    % 
    % 
    % % third subplot
    % subplot(3, 4, 4);
    % plot(cycles, P);
    % title('P(cycles)');
    % xlabel('Cycle Number');
    % ylabel('P');
    % hold on
    % 
    % subplot(3, 4, 5);
    % plot(cycles, e_m);
    % title('e_m(cycles)');
    % xlabel('Cycle Number');
    % ylabel('e_m');
    % hold on
    % 
    % subplot(3, 4, 6);
    % plot(cycles, Eirr);
    % title('Eirr(cycles)');
    % xlabel('Cycle Number');
    % ylabel('Eirr');
    % hold on
    % 
    % subplot(3, 4, 7);
    % plot(cycles, e_c);
    % title('e_c(cycles)');
    % xlabel('Cycle Number');
    % ylabel('e_c');
    % hold on
    % 
    % subplot(3, 4, 8);
    % plot(cycles, Et);
    % title('Et(cycles)');
    % xlabel('Cycle Number');
    % ylabel('Et');
    % hold on
    % 
    % subplot(3, 4, 9);
    % plot(cycles, delta_e_c);
    % title('delta_e_c(cycles)');
    % xlabel('Cycle Number');
    % ylabel('delta_e_c');
    % hold on
    % 
    % subplot(3, 4, 10);
    % plot(cycles, delta_e_m);
    % title('delta_e_m(cycles)');
    % xlabel('Cycle Number');
    % ylabel('delta_e_m');
    % hold on
    % 
    % 
    % % Fourth subplot
    % subplot(3, 4, 11);
    % plot(cycles, Pmin);
    % title('Pmin(cycles)');
    % xlabel('Cycle Number');
    % ylabel('Pmin');
    % hold on
    % 
    % subplot(3, 4, 12);
    % plot(cycles, Eirr + delta_rev);
    % title('Cell swelling(cycles)');
    % xlabel('Cycle Number');
    % ylabel('Swelling');
    % hold on

end
hold off

function y11 = conditionalEquation(y)

if y(4) < y(2)
    y11 = y(11) - 0;
else
    y11 = y(11) - y(4) + y(2);
end
end