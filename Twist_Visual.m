function [smooth_twist] = smoothen(twist,sf)
    smooth_twist=twist;
    if sf==0
        return
    end
    refined=true;
    while refined
        refined=false;
        i=1;
        while i<length(smooth_twist)
            if abs(smooth_twist(i)-smooth_twist(i+1))>sf
                smooth_twist=[smooth_twist(1:i), mean([smooth_twist(i) smooth_twist(i+1)]), smooth_twist(i+1:end)];
                refined=true;
            else
                i=i+1;
            end
        end
    end
end

function [inter] = l_ip(x,y,point)
    tol = 0.001; maxIter = 100; iter = 0;
    while iter<maxIter
        for i=1:length(x)
            if point==x(i)
                inter=y(i);
                return
            end
        end
        [idxr]=find(x>=point,1);
        [idxl]=find(x<=point,1,"last");
        mid_point=mean(x(idxl:idxr));
        inter_mid=(y(idxr)-y(idxl))*(mid_point-x(idxl))/(x(idxr)-x(idxl))+y(idxl);
        
        x = [x(1:idxl); mid_point; x(idxr:end)];
        y = [y(1:idxl); inter_mid; y(idxr:end)];
        mid_idx=find(x==mid_point);

        if abs(mid_point-point)<tol
            inter=inter_mid;
            return
        elseif point<mid_point
            x=x(idxl:mid_idx);
            y=y(idxl:mid_idx);
        else
            x=x(mid_idx:idxr+1);
            y=y(mid_idx:idxr+1);
        end

        iter=iter+1;
    end
end

function [rot_cord] = tw(ini_cod, twist, R)
    rot_cord=zeros(length(twist),3);
    if length(ini_cod)>[1 3]
        for i=1:length(twist)
        rot_cord(i,:)=ini_cod(i,:)*rotz(twist(i));
        % ini_cod=rot_cord(i,:);
        % rot_cord(i,3)=i*(R/length(twist));
        end
    else
        for i=1:length(twist)
        rot_cord(i,:)=ini_cod*rotz(twist(i));
        % ini_cod=rot_cord(i,:);
        rot_cord(i,3)=i*(R/length(twist));
        end
    end
end

function [power] = PT(twist,station,atts,cds,cls,R)
    roh=1.225; B=3; V=9; omega=2*pi*8/60; r=R*(station/15); V_tan=r*omega;
    chord=3.6; a=0; tol = 1e-5; maxIter = 500; iter = 0; 
    
    while iter < maxIter
        flow_ang=rad2deg(atan(V*(1-a)/V_tan));
        att_ang=round((flow_ang-twist),0);
        % [idx]=find(atts>=att_ang);
        Cli=l_ip(atts,cls,att_ang); Cdi=l_ip(atts,cds,att_ang);
        SR=(B*chord)/(pi*r);
        Ct= Cli*cos(deg2rad(flow_ang)) + Cdi*sin(deg2rad(flow_ang));
        Cq= Cli*sin(deg2rad(flow_ang)) - Cdi*cos(deg2rad(flow_ang));
        a_new=1/((4*(sin(deg2rad(flow_ang))^2))/(SR*Ct)+1);
        if abs(a_new - a) < tol
            break
        end
        a = a_new;
        iter = iter + 1;
    end

    Vr=(V*(1-a))/sin(pi*flow_ang/180);
    dt=3*0.5*roh*V^2*chord*5*Ct;
    dg=3*0.5*roh*V^2*chord*5*Cdi;
    dp=3*0.5*roh*V^2*chord*5*omega*Cq;
    power=dp;
end

clear
clc
load("C:\Users\PZWind-AtharS\OneDrive\Documents\MATLAB\NACA64.mat");
ini_codr=[0 0.6 0]; ini_codl=[0 -0.6 0]; statn=10; R=50; maxtwist=13; sf=0.05;

optwist=zeros(1,statn);
power1=zeros(1,statn);

for i=1:statn
    besttwist=-inf; bestPower=-inf;
    for twist1=-maxtwist:0.005:maxtwist
        Powernew=PT(twist1,i,atts,cds,cls,R);
        if Powernew > bestPower
            bestPower=Powernew; besttwist=twist1;
        end
    end
    optwist(i)=besttwist; power1(i)=bestPower;
end
optwist()

smooth_twist=smoothen(optwist,sf);
r=linspace(0, R, length(smooth_twist));

figure
plot(r,smooth_twist);
axis equal
grid on;
xlabel('blade length');
ylabel('twist');

cod_newr= (tw(ini_codr,smooth_twist,R));
cod_newl= (tw(ini_codl,smooth_twist,R));

rot_root=repmat((-1)*smooth_twist(1),length(smooth_twist),1);
cod_newr= (tw(cod_newr(i),rot_root,R));
cod_newl= (tw(cod_newl,rot_root,R));

figure
plot3(cod_newr(:,3),cod_newr(:,1),cod_newr(:,2),'LineWidth',2); hold("on");
plot3(cod_newl(:,3),cod_newl(:,1),cod_newl(:,2),'LineWidth',2)
for i = 1:length(cod_newr(:,1))
    plot3([cod_newr(i,3); cod_newl(i,3)], [cod_newr(i,1); cod_newl(i,1)], [cod_newr(i,2); cod_newl(i,2)]);
end
grid on;
xlabel('blade length');
ylabel('X');
zlabel('Y');
hold("off");
view([1 0 0])
