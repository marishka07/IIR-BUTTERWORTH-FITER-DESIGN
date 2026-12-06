# EXP 3 : IIR-BUTTERWORTH-FITER-DESIGN

## AIM: 

 To design an IIR Butterworth filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 

~~~
clc; 
clear; 
close;

// ===================================================== // BUTTERWORTH DIGITAL IIR LOW PASS FILTER // IMPULSE INVARIANT TRANSFORMATION // =====================================================

// ------------------------------- // INPUT // -------------------------------

T = input("Enter sampling period T: ");

Ap = input("Enter passband attenuation Ap (dB): ");

As = input("Enter stopband attenuation As (dB): ");

Wp = input("Enter passband frequency Wp (rad/sample): ");

Ws = input("Enter stopband frequency Ws (rad/sample): ");

// ------------------------------- // Check specifications // -------------------------------

if As <= Ap then disp("ERROR: As must be greater than Ap."); abort; end

if Ws <= Wp then disp("ERROR: Ws must be greater than Wp."); abort; end

// ===================================================== // STEP 1: DIGITAL TO ANALOG FREQUENCY // Impulse invariant transformation // // Omega = omega/T // =====================================================

Omegap = Wp / T; 
Omegas = Ws / T;

disp(" "); 
disp("Analog passband frequency = "); 
disp(Omegap);

disp("Analog stopband frequency = "); 
disp(Omegas);

// ===================================================== // STEP 2: CALCULATE FILTER ORDER // =====================================================

Ncalc = log10((10^(As/10)-1)/(10^(Ap/10)-1)) /(2*log10(Omegas/Omegap));

N = ceil(Ncalc);

disp(" "); 
disp("Calculated filter order = "); 
disp(Ncalc);

disp("Required integer filter order = "); 
disp(N);

// ===================================================== // STEP 3: CALCULATE CUTOFF FREQUENCY // =====================================================

epsilon = sqrt(10^(Ap/10)-1);

Omegac = Omegap / (epsilon^(1/N));

disp(" "); disp("Cutoff frequency Omega_c = "); disp(Omegac);

// ===================================================== // STEP 4: CALCULATE BUTTERWORTH POLES // =====================================================

p = [];

for k = 1:N

theta = %pi*(2*k + N - 1)/(2*N);

pk = Omegac * exp(%i*theta);

if real(pk) < 0 then
    p = [p pk];
end
end

disp(" "); disp("Analog Butterworth poles:"); disp(p);

// ===================================================== // STEP 5: FIND ANALOG TRANSFER FUNCTION // =====================================================

den = poly(p, "s");

num = Omegac^N;

disp(" "); 
disp("Analog Transfer Function:"); 
disp("Numerator = "); 
disp(num);

disp("Denominator = "); 
disp(den);

// ===================================================== // STEP 6: FIND RESIDUES MANUALLY // // H(s) = num / product(s-pk) // // Residue at pole pk: // // rk = num / product(pk-pm) // =====================================================

L = length(p);

r = zeros(1,L);

for k = 1:L

product_value = 1;

for m = 1:L

    if m <> k then
        product_value = product_value * (p(k)-p(m));
    end

end

r(k) = num / product_value;
end

disp(" "); disp("Analog residues:"); disp(r);

// ===================================================== // STEP 7: IMPULSE INVARIANT TRANSFORMATION // // z_k = exp(p_k*T) // =====================================================

zd = exp(p*T);

rd = T*r;

disp(" "); disp("Digital poles:"); disp(zd);

disp("Digital residues:"); disp(rd);

// ===================================================== // STEP 8: FORM DIGITAL TRANSFER FUNCTION // // H(z) = sum [rd(k)/(z-zd(k))] // // Common denominator: // product(z-zd(k)) // =====================================================

denz = poly(zd, "z");

den_coeff = coeff(denz);

// ------------------------------- // Digital numerator // -------------------------------

numz = zeros(1,L);

for k = 1:L

other_poles = [];

for m = 1:L

    if m <> k then
        other_poles = [other_poles zd(m)];
    end

end

temp = poly(other_poles, "z");

numz = numz + rd(k)*coeff(temp);
end

// ===================================================== // STEP 9: DISPLAY DIGITAL FILTER // =====================================================

disp(" "); disp("===================================="); disp("DIGITAL FILTER"); disp("====================================");

disp("Numerator coefficients:"); disp(real(numz));

disp("Denominator coefficients:"); disp(real(den_coeff));

// ===================================================== // STEP 10: FREQUENCY RESPONSE // =====================================================

w = linspace(0,%pi,1000);

H = zeros(1,length(w));

for i = 1:length(w)

z = exp(%i*w(i));

numerator = 0;
denominator = 0;

for k = 1:length(numz)
    numerator = numerator + numz(k)*z^(length(numz)-k);
end

for k = 1:length(den_coeff)
    denominator = denominator + den_coeff(k)*z^(length(den_coeff)-k);
end

H(i) = numerator/denominator;
end

// Magnitude response

Mag = abs(H);

Mag_dB = 20*log10(Mag + 1e-12);

// ===================================================== // STEP 11: PLOT // =====================================================

figure();

plot(w/%pi,Mag_dB);

xlabel("Frequency (x pi rad/sample)"); 
ylabel("Magnitude (dB)");

title("Butterworth Digital IIR Low Pass Filter"); 
xgrid();
~~~

## PROGRAM (HPF): 
~~~
clc; clear; close;

// ===================================================== // BUTTERWORTH DIGITAL IIR BAND PASS FILTER // IMPULSE INVARIANT TRANSFORMATION // =====================================================

// INPUT

T = input("Enter sampling period T: ");

Ap = input("Enter passband attenuation Ap (dB): ");

As = input("Enter stopband attenuation As (dB): ");

Wp1 = input("Enter lower passband frequency Wp1: ");

Wp2 = input("Enter upper passband frequency Wp2: ");

Ws1 = input("Enter lower stopband frequency Ws1: ");

Ws2 = input("Enter upper stopband frequency Ws2: ");

// CHECK

if As <= Ap then disp("ERROR: As must be greater than Ap."); abort; end

if Ws1 >= Wp1 then disp("ERROR: Ws1 must be less than Wp1."); abort; end

if Wp1 >= Wp2 then disp("ERROR: Wp1 must be less than Wp2."); abort; end

if Wp2 >= Ws2 then disp("ERROR: Wp2 must be less than Ws2."); abort; end

// ===================================================== // STEP 1: DIGITAL TO ANALOG // =====================================================

Omegap1 = Wp1/T; Omegap2 = Wp2/T;

Omegas1 = Ws1/T; Omegas2 = Ws2/T;

// ===================================================== // STEP 2: BAND PASS TO LOW PASS // =====================================================

B = Omegap2 - Omegap1;

Omeg0 = sqrt(Omegap1*Omegap2);

// Transform stopband frequencies

Ws_L1 = abs((Omegas1^2-Omeg0^2)/(B*Omegas1));

Ws_L2 = abs((Omegas2^2-Omeg0^2)/(B*Omegas2));

Ws_L = min(Ws_L1,Ws_L2);

// ===================================================== // STEP 3: FILTER ORDER // =====================================================

epsilon = sqrt(10^(Ap/10)-1);

Ncalc = log10((10^(As/10)-1)/(10^(Ap/10)-1)) /(2*log10(Ws_L));

N = ceil(Ncalc);

disp(" "); disp("Calculated filter order = "); disp(Ncalc);

disp("Required integer filter order = "); disp(N);

// ===================================================== // STEP 4: LOW PASS CUTOFF // =====================================================

Oc_lp = 1/(epsilon^(1/N));

// ===================================================== // STEP 5: LOW PASS BUTTERWORTH POLES // =====================================================

p_lp = [];

for k = 1:N

theta = %pi*(2*k+N-1)/(2*N);

pk = Oc_lp*exp(%i*theta);

if real(pk)<0 then
    p_lp = [p_lp pk];
end
end

// ===================================================== // STEP 6: LOW PASS TO BAND PASS // // s_lp = (s^2 + Omeg0^2)/(Bs) // // Solve: // s^2 - Bp*s + Omeg0^2 = 0 // =====================================================

p = [];

for k = 1:length(p_lp)

pk = p_lp(k);

root1 = (B*pk + sqrt((B*pk)^2-4*Omeg0^2))/2;

root2 = (B*pk - sqrt((B*pk)^2-4*Omeg0^2))/2;

if real(root1)<0 then
    p = [p root1];
end

if real(root2)<0 then
    p = [p root2];
end
end

Nbp = length(p);

disp(" "); disp("Analog band pass poles:"); disp(p);

// ===================================================== // STEP 7: ANALOG TRANSFER FUNCTION // =====================================================

den = poly(p,"s");

num = 1;

for k = 1:Nbp num = num*B; end

disp(" "); disp("Analog numerator:"); disp(num);

disp("Analog denominator:"); disp(den);

// ===================================================== // STEP 8: RESIDUES // =====================================================

r = zeros(1,Nbp);

for k = 1:Nbp

product_value = 1;

for m = 1:Nbp

    if m<>k then
        product_value = product_value*(p(k)-p(m));
    end

end

r(k) = num/product_value;
end

// ===================================================== // STEP 9: IMPULSE INVARIANT TRANSFORMATION // =====================================================

zd = exp(p*T);

rd = T*r;

// ===================================================== // STEP 10: DIGITAL TRANSFER FUNCTION // =====================================================

denz = poly(zd,"z");

den_coeff = coeff(denz);

numz = zeros(1,Nbp);

for k = 1:Nbp

other_poles = [];

for m = 1:Nbp

    if m<>k then
        other_poles = [other_poles zd(m)];
    end

end

temp = poly(other_poles,"z");

numz = numz + rd(k)*coeff(temp);
end

// ===================================================== // DISPLAY // =====================================================

disp(" "); disp("================================="); disp("DIGITAL BAND PASS FILTER"); disp("=================================");

disp("Numerator coefficients:"); disp(real(numz));

disp("Denominator coefficients:"); disp(real(den_coeff));

// ===================================================== // FREQUENCY RESPONSE // =====================================================

w = linspace(0,%pi,1000);

H = zeros(1,length(w));

for i = 1:length(w)

z = exp(%i*w(i));

numerator = 0;
denominator = 0;

for k = 1:length(numz)
    numerator = numerator + numz(k)*z^(length(numz)-k);
end

for k = 1:length(den_coeff)
    denominator = denominator + den_coeff(k)*z^(length(den_coeff)-k);
end

H(i) = numerator/denominator;
end

Mag_dB = 20*log10(abs(H)+1e-12);

// PLOT

figure();

plot(w/%pi,Mag_dB);

xlabel("Frequency (x pi rad/sample)"); ylabel("Magnitude (dB)");

title("Butterworth Digital IIR Band Pass Filter");

xgrid();
~~~


## OUTPUT (LPF) : 
<img width="1915" height="1007" alt="image" src="https://github.com/user-attachments/assets/04bb3f06-cb6b-4ed1-8fb6-ca86e6bde6f9" />

## OUTPUT (HPF) : 
<img width="1917" height="1007" alt="image" src="https://github.com/user-attachments/assets/98bffe9f-53b0-46ac-b7ee-9d75c5622f1b" />

## RESULT: 
Thus , the program was run successfully for the butterworth filter design
