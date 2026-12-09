pkg load ocl;

C=0.3;

R = 1;
ro = 1.7;
ri = 0.3;
alp2 = 20*pi/180;
n = 20;
rc = 0.1;

tup=(ro-R);
tdown=(ri-R);
x1 = 0.5-(tup-rc)*tan(alp2)-rc/cos(alp2);
x2 = x1+rc*cos(alp2);
x4 = 0.5-(tdown+rc)*tan(alp2)+rc/cos(alp2);
x3 = x4-rc*cos(alp2);

tf = @(x) (0.5-x)/tan(alp2);
cf = @(x,y,t,s) s*sqrt(rc^2-(t-x).^2) + y;

ftooth = @(t) (t<x1).*tup + ...
      (x1<=t & t<x2).*cf(x1,tup-rc,t,1) + ...
      (x2<=t & t<x3).*tf(t) + ...
      (x3<=t & t<x4).*cf(x4,tdown+rc,t,-1) + ...
      (x4<=t).*tdown;

s = @(x) size(x,2);

global Rot
Rot = @(alp) reshape([
    reshape(cos(alp),1,1,s(alp)) ,reshape(-sin(alp),1,1,s(alp));
    reshape(sin(alp),1,1,s(alp)), reshape(cos(alp),1,1,s(alp));
  ],2,2,s(alp));

K = sqrt(1+C^2)/C/(1+exp(2*pi*C));
S = @(alp) K*(exp(C*alp)-1);
S(2*pi)

rack = @(t) [reshape(ftooth(abs(t-2-2*floor(t/2-0.5))),1,s(t)); reshape(t,1,s(t))];
plot(rack([-1:0.1:1])(1,:),rack([-1:0.1:1])(2,:));
rack1 = @(t) rack(t/S(2*pi)*n*2)*S(2*pi)/2/n;
plot(rack1([0:0.01:S(2*pi)])(1,:),rack1([0:0.01:S(2*pi)])(2,:));
rack2 = @(t) [-rack1(t)(1,:); rack1(t)(2,:)];


u_res = 10000;
v_res = 10000;



% tr_x = @(t) ones(size(t))*R + t/5;
% tr_y = @(t) -(t.*R + t.*t.*R./10);
% tr_rot = @(t) t;



r = @(alp) exp(C*alp)/(1+exp(2*pi*C));

Alp = @(S) log(S/K+1)/C;



% tr_rot = @(t) zeros(size(t));

tr_x = @(t) cos(t).*r(t) - sin(t).*(-S(t));
tr_y = @(t) sin(t).*r(t) + cos(t).*(-S(t));
tr_rot = @(t) t;

transform = {tr_x, tr_y, tr_rot};

su = linspace(0, 2*pi, u_res);
sv = linspace(0, S(2*pi), v_res);

_gear1 = CurvilinearGear(n, rack1(sv), transform, su, sv).*[1;-1];
_gear2 = CurvilinearGear(n, rack2(sv), transform, su, sv).*[1;-1];

axis equal;
hold on;
axis([-3*R 3*R -2*R 2*R]);

p1 = fill(_gear1(1,:),_gear1(2,:),"r");
p2 = fill(_gear2(1,:),_gear2(2,:),"b");

frames = 1000;

beta = atan(0.2);

rec1 = zeros([frames, size(_gear1)]);
rec2 = zeros([frames, size(_gear2)]);

for i=1:frames-10
  disp(i);
  t = i/frames;
  w = 2*pi;
  alp1 = w*t;
  
  alp2 = 1/C*log(1+exp(2*pi*C)-exp(C*alp1))+pi;

  gear1 = Rot(alp1)*_gear1;
  gear2 = Rot(alp2)*_gear2;

  gear1 += [-0.5; 0];
  gear2 += [0.5;0];

  rec1(i,:,:,:) = gear1;
  rec2(i,:,:,:) = gear2;

endfor


while 1
  for i=1:frames-10
    set(p1, "xdata", rec1(i,1,:,:)(:), "ydata", rec1(i,2,:,:)(:));
    set(p2, "xdata", rec2(i,1,:,:)(:), "ydata", rec2(i,2,:,:)(:));
    drawnow;
    pause(0.01);
  endfor
endwhile

