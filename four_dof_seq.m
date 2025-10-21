clc; clear; close all;

% DH Parameters: [theta d a alpha]
L1 = 0.2; L2 = 0.35; L3 = 0.3; L4 = 0.2;
DH = [ 0   L1   0    pi/2;   % Joint 1: base rotation
       0   0    L2   0;      % Joint 2: shoulder
       0   0    L3   0;      % Joint 3: elbow
       0   0    L4    0 ];    % Joint 4: wrist/end effector

% Target Positions [x; y; z]
targets = [ 0.4  0.8  0.2;
            0.3  0.6  0.4;
            0.2  -0.5  0.3;
            0.0  0.7  0.5 ]';

% PD Gains and Simulation Settings
Kp = 170 * ones(4,1);
Kd = 10 * ones(4,1);
dt = 0.01;
steps = 50;
q_current = zeros(4,1);
qd_current = zeros(4,1);

% Figure for visualization
figure;
axis equal;
xlim([-0.8 0.8]); ylim([-0.8 0.8]); zlim([0 1.2]);
xlabel('X'); ylabel('Y'); zlabel('Z');
view(45, 30); grid on; hold on;

% Serial Communication
s = serialport("COM10", 115200);
configureTerminator(s, "LF");  % Arduino sends println with LF by default
flush(s);                      % Clear old boot data
disp("Waiting for Arduino...");

% Wait for 'READY' from Arduino
ready = false;
timeout = 10;  % seconds
tic;
while toc < timeout
    if s.NumBytesAvailable > 0
        line = readline(s);
        disp("Arduino: " + line);
        if contains(line, "READY", 'IgnoreCase', true)
            ready = true;
            break;
        end
    end
end

if ~ready
    error("Arduino did not respond with READY in time.");
end

disp("Arduino is ready. Starting control...");
% Then send your angles


% Loop through targets
for idx = 1:size(targets,2)
    target_pos = targets(:,idx);
    q_target = myInverseKinematics(DH, q_current, target_pos);

    traj = zeros(4, steps);
    for i = 1:4
        traj(i,:) = linspace(q_current(i), q_target(i), steps);
    end

    q_log = zeros(4, steps);
    for t = 1:steps
        q_des = traj(:,t);
        qd_des = zeros(4,1);
        error = q_des - q_current;
        error_dot = qd_des - qd_current;
        torque = Kp .* error + Kd .* error_dot;
        qdd = torque;

        qd_current = qd_current + qdd * dt;
        q_current = q_current + qd_current * dt;
        q_log(:,t) = q_current;

        clf;
        T_all = forwardKinematics(DH, q_log(:,t));
         plotArm(T_all);
        hold on;
        plot3(target_pos(1), target_pos(2), target_pos(3), 'kp', 'MarkerSize',12,'MarkerFaceColor','g');
        title(['Target ', num2str(idx), ' | Step ', num2str(t)]);
        xlim([-0.8 0.8]); ylim([-0.8 0.8]); zlim([0 1.2]);
        xlabel('X'); ylabel('Y'); zlabel('Z');
        view(45, 30); grid on;
        drawnow;
        % Send angles to Arduino
        angles_deg = rad2deg(q_log(:,t));
        msg = sprintf('%.2f,%.2f,%.2f,%.2f\n', angles_deg(1), angles_deg(2), angles_deg(3), angles_deg(4));
        flush(s);
        write(s, msg, "string");
        pause(0.05); % give time to process
    end
end

% --- Functions ---
function T_all = forwardKinematics(DH, q)
    T = eye(4);
    T_all = zeros(4, 4, length(q));
    for i = 1:length(q)
        theta = q(i) + DH(i,1);
        d = DH(i,2);
        a = DH(i,3);
        alpha = DH(i,4);
        A = [cos(theta), -sin(theta)*cos(alpha),  sin(theta)*sin(alpha), a*cos(theta);
             sin(theta),  cos(theta)*cos(alpha), -cos(theta)*sin(alpha), a*sin(theta);
             0,           sin(alpha),            cos(alpha),          d;
             0,                0,                    0,               1];
        T = T * A;
        T_all(:,:,i) = T;
    end
end

function q = myInverseKinematics(DH, q0, target)
    q = q0;
    alpha = 0.01;
    for i = 1:1000
        T = forwardKinematics(DH, q);
        pos = T(1:3,4,end);
        error = target - pos;
        if norm(error) < 1e-4
            break;
        end
        lambda = 0.01;                 % damping factor
        J = numericalJacobian(DH, q);
        JJt = J*J';
        q = q + alpha * J' * ((JJt + lambda^2 * eye(size(JJt))) \ error);

    end
end

function J = numericalJacobian(DH, q)
    delta = 1e-6;
    J = zeros(3, length(q));
    T = forwardKinematics(DH, q);
    p0 = T(1:3,4,end);
    for i = 1:length(q)
        dq = q;
        dq(i) = dq(i) + delta;
        T_new = forwardKinematics(DH, dq);
        p = T_new(1:3,4,end);
        J(:,i) = (p - p0) / delta;
    end
end

function plotArm(T_all)
    origin = [0; 0; 0; 1];
    P = zeros(3, size(T_all, 3)+1);
    P(:,1) = origin(1:3);
    for i = 1:size(T_all,3)
        P(:,i+1) = T_all(1:3,4,i);
    end
    plot3(P(1,:), P(2,:), P(3,:), '-o', 'LineWidth', 3, 'MarkerSize', 6, ...
        'MarkerFaceColor', 'r', 'Color', 'b');
end
clear s

