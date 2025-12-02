% SignalsAndSystemsLab14
%% Part 1
% 1-1
b = [1 -1 0];
a = [1 7 12];
zs = roots(b);
ps = roots(a);

% 1-2
b = [1 -1];        
a = [1 7 12];      
zs2 = roots(b);     
ps2 = roots(a);   

% 1-4
b = [1 0.6];
a = [1 -2.5 2.39 -1.335];

[ps, zs] = dpzplot(b, a); 

zs_roots = roots([1 0.6 0 0]);
ps_roots = roots([1 -2.5 2.39 -1.335]);

% 1-5
b = [1 0.6];
a = [1 -2.5 2.39 -1.335];

figure;

% ROC 1: |z| > 1.5  
subplot(2,2,1);
[ps1, zs1] = dpzplot(b, a, 2);
title('SS ROC: |z| > 1.5');

% ROC 2: 0.9434 < |z| < 1.5 
subplot(2,2,2);
[ps2, zs2] = dpzplot(b, a, 1);
title('SS ROC: 0.9434 < |z| < 1.5');

% ROC 3: |z| < 0.9434 
subplot(2,2,3);
[ps3, zs3] = dpzplot(b, a, 0.5);
title('SS ROC: |z| < 0.9434');

%% Part 2
% 2-1 
omega       = (0:511)*pi/256;
unit_circle = exp(1j*omega);
% Part 2-1
b1 = [1];
a1 = [1 -0.9 0.81];

[ps1, zs1] = dpzplot(b1, a1);   
title('SS Pole-Zero Plot for H_1(z)')

% 2-3
ps1 = roots(a1);    
zs1 = roots(b1);    

polevectors1  = ones(2,1) * unit_circle - ps1 * ones(1,512);
zerovectors1  = ones(1,1) * unit_circle - zs1 * ones(1,512);  

% 2-4
polelength1  = abs(polevectors1);
zerolength1  = abs(zerovectors1);

% 2-5
poleangle1   = angle(polevectors1);
zeroangle1   = angle(zerovectors1);

% 2-6
b1 = [1];
a1 = [1 -0.9 0.81];

ps1 = roots(a1);                  
zs1 = [];                         

% Distances 
polevectors1 = ones(2,1)*unit_circle - ps1*ones(1,512);
polelength1  = abs(polevectors1); 

% Product of distances to poles
Dp1 = prod(polelength1,1);       


Dz1 = ones(1,512);

figure;

% distance to zeros
subplot(2,2,1);
plot(omega, Dz1);
xlabel('\omega'); ylabel('D_z(\omega)');
title('SS Distance to zeros (H_1)');

% 1 / distance to poles
subplot(2,2,2);
plot(omega, 1./Dp1);
xlabel('\omega'); ylabel('1 / D_p(\omega)');
title('SS 1 / Distance to poles (H_1)');

% overall magnitude approximation Dz / Dp
subplot(2,2,3);
plot(omega, Dz1 ./ Dp1);
xlabel('\omega'); ylabel('D_z(\omega) / D_p(\omega)');
title('SS Approx. |H_1(e^{j\omega})|');

% 2-9

H1 = freqz(b1, a1, 512, 'whole'); 

% true |H1(e^{j\omega})| from freqz
subplot(2,2,4);
plot(omega, abs(H1));
xlabel('\omega'); ylabel('|H_1(e^{j\omega})|');
title('SS Magnitude |H_1(e^{j\omega})| from freqz');

% 2-10
poleangle1  = angle(polevectors1);  
zeroangle1 = zeros(1,512);        


sum_poleangle1 = sum(poleangle1, 1);

phi_zero = zeroangle1;               
phi_pole = -sum_poleangle1;        
phi_total = phi_zero + phi_pole;     

phi_freqz = angle(H1);

figure;

subplot(2,2,1);
plot(omega, phi_zero);
xlabel('\omega'); ylabel('\angle');
title('SS Zero phase contribution (H_1)');

subplot(2,2,2);
plot(omega, phi_pole);
xlabel('\omega'); ylabel('\angle');
title('SS Pole phase contribution (H_1)');

subplot(2,2,3);
plot(omega, phi_total);
xlabel('\omega'); ylabel('\angle');
title('SS Approx. total phase from geometry');

subplot(2,2,4);
plot(omega, phi_freqz);
xlabel('\omega'); ylabel('\angle H_1(e^{j\omega})');
title('SS Phase from freqz');

%% Part 2-11 SECOND TRANSFER FUNCTION
b2 = [1 0.8];
a2 = [1 -0.8 0.72];

ps2 = roots(a2);
zs2 = roots(b2);          

omega       = (0:511)*pi/256;
unit_circle = exp(1j*omega);

polevectors2 = ones(length(ps2),1)*unit_circle - ps2*ones(1,512);
zerovectors2 = ones(length(zs2),1)*unit_circle - zs2*ones(1,512);

polelength2 = abs(polevectors2);
zerolength2 = abs(zerovectors2);

Dp2 = prod(polelength2,1);   
Dz2 = prod(zerolength2,1);    

% dpzplot
b2 = [1 0.8];
a2 = [1 -0.8 0.72];

figure;
[ps2, zs2] = dpzplot(b2, a2);
title('SS Pole-Zero Plot for H_2(z) = (1 + 0.8z^{-1}) / (1 - 0.8z^{-1} + 0.72z^{-2})');

% Mag Plots
figure;

subplot(2,2,1);  
plot(omega, Dz2);
xlabel('\omega'); ylabel('D_z(\omega)');
title('SS Distance to zeros (H_2)');

subplot(2,2,2);  
plot(omega, 1./Dp2);
xlabel('\omega'); ylabel('1 / D_p(\omega)');
title('SS 1 / Distance to poles (H_2)');

subplot(2,2,3);  
plot(omega, Dz2 ./ Dp2);
xlabel('\omega'); ylabel('D_z / D_p');
title('SS Approx. |H_2(e^{j\omega})|');

H2 = freqz(b2, a2, 512, 'whole');
subplot(2,2,4); 
plot(omega, abs(H2));
xlabel('\omega'); ylabel('|H_2(e^{j\omega})|');
title('SS Magnitude |H_2(e^{j\omega})| from freqz');

% Phase Plots
poleangle2 = angle(polevectors2);
zeroangle2 = angle(zerovectors2);

sum_poleangle2 = sum(poleangle2,1);
sum_zeroangle2 = sum(zeroangle2,1);

phi_zero2  = sum_zeroangle2;
phi_pole2  = -sum_poleangle2;
phi_total2 = phi_zero2 + phi_pole2;

phi_freqz2 = angle(H2);

figure;

subplot(2,2,1);
plot(omega, phi_zero2);
xlabel('\omega'); ylabel('\angle');
title('SS Zero phase (H_2)');

subplot(2,2,2);
plot(omega, phi_pole2);
xlabel('\omega'); ylabel('\angle');
title('Pole phase (H_2)');

subplot(2,2,3);
plot(omega, phi_total2);
xlabel('\omega'); ylabel('\angle');
title('SS Approx. total phase (H_2)');

subplot(2,2,4);
plot(omega, phi_freqz2);
xlabel('\omega'); ylabel('\angle H_2(e^{j\omega})');
title('SS Phase from freqz (H_2)');

%% Part 2-12 THIRD TRANSFER FUNCTION

% H3(z) = (1 - z^{-1}) / (1 - 1.6 z^{-1} + 0.81 z^{-2})

b3 = [1 -1];         
a3 = [1 -1.6 0.81];   

figure;
[ps3, zs3] = dpzplot(b3, a3);
title('Pole-Zero Plot for H_3(z)');


omega       = (0:511) * pi/256;    
unit_circle = exp(1j * omega);      

ps3 = roots(a3);                  
zs3 = roots(b3);                   

polevectors3 = ones(length(ps3),1) * unit_circle - ps3 * ones(1,512);
zerovectors3 = ones(length(zs3),1) * unit_circle - zs3 * ones(1,512);

polelength3 = abs(polevectors3);   
zerolength3 = abs(zerovectors3);    


Dp3 = prod(polelength3, 1);       
Dz3 = prod(zerolength3, 1);         

H3 = freqz(b3, a3, 512, 'whole');

% dpzplot
figure;
dpzplot(b3, a3);
title('SS Pole-Zero Plot ');

% distance plots
figure;

%  distance to zeros
subplot(2,2,1);
plot(omega, Dz3);
xlabel('\omega'); ylabel('D_z(\omega)');
title('SS Distance to zeros (H_3)');

%  1 / distance to poles
subplot(2,2,2);
plot(omega, 1 ./ Dp3);
xlabel('\omega'); ylabel('1 / D_p(\omega)');
title('SS 1 / Distance to poles (H_3)');

% geometric |H3(e^{j\omega})| ≈ Dz / Dp
subplot(2,2,3);
plot(omega, Dz3 ./ Dp3);
xlabel('\omega'); ylabel('D_z(\omega) / D_p(\omega)');
title('SS Approx. |H_3(e^{j\omega})| from geometry');

%  true |H3(e^{j\omega})| from freqz
subplot(2,2,4);
plot(omega, abs(H3));
xlabel('\omega'); ylabel('|H_3(e^{j\omega})|');
title('SS Magnitude |H_3(e^{j\omega})| from freqz');


poleangle3 = angle(polevectors3);  
zeroangle3 = angle(zerovectors3);  


sum_poleangle3 = sum(poleangle3, 1);
sum_zeroangle3 = sum(zeroangle3, 1);

phi_zero3  = sum_zeroangle3;        
phi_pole3  = -sum_poleangle3;      
phi_total3 = phi_zero3 + phi_pole3; 

phi_freqz3 = angle(H3);

% phase plots
figure;

subplot(2,2,1);
plot(omega, phi_zero3);
xlabel('\omega'); ylabel('\angle');
title('SS Zero phase contribution (H_3)');

subplot(2,2,2);
plot(omega, phi_pole3);
xlabel('\omega'); ylabel('\angle');
title('SS Pole phase contribution (H_3)');

subplot(2,2,3);
plot(omega, phi_total3);
xlabel('\omega'); ylabel('\angle');
title('SS Approx. total phase from geometry (H_3)');

subplot(2,2,4);
plot(omega, phi_freqz3);
xlabel('\omega'); ylabel('\angle H_3(e^{j\omega})');
title('SS Phase from freqz (H_3)');

%% Part 3
% 3-2
bc = [4];     
ac = [1 6];    

figure;
[ps_c, zs_c] = cpzplot(bc, ac);  
title('SS Pole-Zero Plot of H_c(s) = 4 / (s + 6)');

% 3-2 with freqz

bc = [4];       
ac = [1 6];      
omega = -10 : 0.25 : 10;  
Hc = freqs(bc, ac, omega);

% Plot 
figure;
plot(omega, abs(Hc), 'LineWidth', 1.5); 
xlabel('\omega (rad/sec)');
ylabel('|H_c(j\omega)|');
title('SS Magnitude of H_c(j\omega) = 4 / (j\omega + 6)');
grid on;

%Part 3-4 

bb = 0.5;
ab = [1 -0.25];

bf = [0 2];
af = [1 2];

figure;

% Pole-zero plots 
subplot(2,2,1);
dpzplot(bb, ab);
title('SS Backward Euler Hb(z), Dt = 0.5');

subplot(2,2,2);
dpzplot(bf, af);
title('SS Forward Euler Hf(z), Dt = 0.5');

[Hb, w] = freqz(bb, ab, 512, 'whole');
[Hf, ~] = freqz(bf, af, 512, 'whole');

% Mag plots 
subplot(2,2,3);
plot(w, abs(Hb), 'LineWidth', 1.5);
xlabel('\omega'); ylabel('|Hb(e^{j\omega})|');
title('SS Magnitude of Backward Euler');

subplot(2,2,4);
plot(w, abs(Hf), 'LineWidth', 1.5);
xlabel('\omega'); ylabel('|Hf(e^{j\omega})|');
title('SS Magnitude of Forward Euler');

% 3-6 

NUM = [4];
DEN = [1 6];

figure;

fs1 = 1 / 0.5;
[NUMd1, DENd1] = bilinear(NUM, DEN, fs1);

subplot(2,2,1);
dpzplot(NUMd1, DENd1);
title('SS Bilinear: Dt = 0.5, pole-zero');

[H1, w1] = freqz(NUMd1, DENd1, 512, 'whole');   

subplot(2,2,3);
plot(w1, abs(H1), 'LineWidth', 1.5);
xlabel('\omega'); ylabel('|H(e^{j\omega})|');
title('SS Bilinear Magnitude, Dt = 0.5');

fs2 = 1 / 1;
[NUMd2, DENd2] = bilinear(NUM, DEN, fs2);

subplot(2,2,2);
dpzplot(NUMd2, DENd2);
title('SS Bilinear: Dt = 1, pole-zero');

[H2, w2] = freqz(NUMd2, DENd2, 512, 'whole'); 

subplot(2,2,4);
plot(w2, abs(H2), 'LineWidth', 1.5);
xlabel('\omega'); ylabel('|H(e^{j\omega})|');
title('SS Bilinear Magnitude, Dt = 1');

% 3-7
Dt = 0.5;
A = 2/Dt + 6;
B = -2/Dt + 6;

b_hand = [4/A 4/A];
a_hand = [1 B/A];

fs = 1 / Dt;
[b_mat, a_mat] = bilinear([4], [1 6], fs);

