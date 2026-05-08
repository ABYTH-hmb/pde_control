clear all

%pde 主程序
L = 59; M = 2001; h = 0.34482; dt = 0.04995;
S = zeros(L,L,M);I = zeros(L,L,M);p = zeros(L,L,M);P1 = zeros(L,L,M);P2 = zeros(L,L,M);
U = zeros(L,L,M);V = zeros(L,L,M);q = zeros(L,L,M);Q1 = zeros(L,L,M);Q2 = zeros(L,L,M);


for k = 1:10
    [S,I1,U,V1] = state_eq(I,V,p,q);
    [P1, P2,Q1,Q2] = costate_eq(S,I1,U,V1,p,q);
    for N = 1 : 1:M
        for i = 2 : L-1
            for j=2:L-1
              A = 10*(-S(i,j,N)*(V1(i+1,j,N)-V1(i,j,N))*(P1(i+1,j,N)-P1(i,j,N))-S(i,j,N)*(V1(i,j+1,N)-V1(i,j,N))*(P1(i,j+1,N)-P1(i,j,N)));
                  B=10*(-U(i,j,N)*(I1(i+1,j,N)-I1(i,j,N))*(Q1(i+1,j,N)-Q1(i,j,N))-U(i,j,N)*(I1(i,j+1,N)-I1(i,j,N))*(Q1(i,j+1,N)-Q1(i,j,N)));
          p(i,j,N) = min(3,max(1,A)); 
              q(i,j,N)=min(3,max(1,B));
            % p(i,j,N) = 0;
             %q(i,j,N) = 0;
            end
        end
        for j=2:L-1
            p(1,j,N) = p(2,j,N);  
            p(L,j,N) = p(L-1,j,N);

            q(1,j,N) = q(2,j,N);  
            q(L,j,N) = q(L-1,j,N);
        end
        for i = 1:L
            q(i,1,N) = q(i,2,N); 
            q(i,L,N) = q(i,L-1,N);
        end
    end
    I = I1;V=V1;
end

% 提取第一个时间层的感染密度
I_0 = I(:,:,1);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(1);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(I_0,2)), ...   % x 轴：0~20
         linspace(0,20,size(I_0,1)), ...   % y 轴：0~20
         I_0 );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_1(x,y,0)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)


% 提取最后一个时间层的感染密度
I_1 = I(:,:,101);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(2);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(I_1,2)), ...   % x 轴：0~20
         linspace(0,20,size(I_1,1)), ...   % y 轴：0~20
         I_1 );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_1(x,y,25)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)


% 提取最后一个时间层的感染密度
I_2 = I(:,:,301);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(3);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(I_2,2)), ...   % x 轴：0~20
         linspace(0,20,size(I_2,1)), ...   % y 轴：0~20
         I_2 );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_1(x,y,50)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)



% 提取最后一个时间层的感染密度
I_final = I(:,:,501);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(4);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(I_final,2)), ...   % x 轴：0~20
         linspace(0,20,size(I_final,1)), ...   % y 轴：0~20
         I_final );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_1(x,y,100)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)









 p_0 = p(:,:,1);
% 
 figure(5);
imagesc( linspace(0,20,size(p_0,2)), ...   % x 轴：0~20
         linspace(0,20,size(p_0,1)), ...   % y 轴：0~20
         p_0 );          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
 colormap(jet);            % 可选：换个颜色映射
 title('\chi_1(x,y,0)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)


 p_1 = p(:,:,251);
% 
 figure(6);
imagesc( linspace(0,20,size(p_1,2)), ...   % x 轴：0~20
         linspace(0,20,size(p_1,1)), ...   % y 轴：0~20
         p_1 );          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
 colormap(jet);            % 可选：换个颜色映射
 title('\chi_1(x,y,25)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)



 p_2 = p(:,:,501);
% 
 figure(7);
imagesc( linspace(0,20,size(p_2,2)), ...   % x 轴：0~20
         linspace(0,20,size(p_2,1)), ...   % y 轴：0~20
         p_2 );          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
 colormap(jet);            % 可选：换个颜色映射
 title('\chi_1(x,y,50)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)






 p_3 = p(:,:,1501);
% 
 figure(81);
imagesc( linspace(0,20,size(p_3,2)), ...   % x 轴：0~20
         linspace(0,20,size(p_3,1)), ...   % y 轴：0~20
         p_3);          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
 colormap(jet);            % 可选：换个颜色映射
 title('\chi_1(x,y,100)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)


Q_4 = zeros(2001,1);
% 逐层积分
for k = 1:2001
    Q_4(k) = h*h * sum(p(2:L,2:L,k),'all');
end

figure(8)
plot(0:0.05:100,Q_4,'LineWidth',3)
xlabel('t(month)')
ylabel('\int_{0}^{20}\int_0^{20}\chi_1(x,y,t)dxdy')
set(gca,'FontSize',20)
grid on
hold on


V_0 = V(:,:,1);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(9);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(V_0,2)), ...   % x 轴：0~20
         linspace(0,20,size(V_0,1)), ...   % y 轴：0~20
         V_0);                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_2(x,y,0)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)


V_1 = V(:,:,101);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(10);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(V_1,2)), ...   % x 轴：0~20
         linspace(0,20,size(V_1,1)), ...   % y 轴：0~20
         V_1 );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_2(x,y,25)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)


V_2 = V(:,:,301);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(11);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(V_2,2)), ...   % x 轴：0~20
         linspace(0,20,size(V_2,1)), ...   % y 轴：0~20
         V_2 );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_2(x,y,50)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)


V_final = V(:,:,501);      % 等价于 I(:,:,1001)
%P2_final = P2(:,:,1000)
% 画图
figure(12);
% 假设 I_final 已经得到
imagesc( linspace(0,20,size(V_final,2)), ...   % x 轴：0~20
         linspace(0,20,size(V_final,1)), ...   % y 轴：0~20
         V_final );                            % 图像数据
axis image equal                              % 保持比例
set(gca,'YDir','normal')                      % 让 y 轴正向朝上
colorbar
colormap(jet)
title('V_2(x,y,100)')
xlabel('x')
ylabel('y')
set(gca,'FontSize',20)




 q_0 = q(:,:,1);
% 
 figure(13);
imagesc( linspace(0,20,size(q_0,2)), ...   % x 轴：0~20
         linspace(0,20,size(q_0,1)), ...   % y 轴：0~20
         q_0);          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
colormap(jet);            % 可选：换个颜色映射
 title('\chi_2(x,y,0)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)



 q_1 = q(:,:,251);
% 
 figure(14);
imagesc( linspace(0,20,size(q_1,2)), ...   % x 轴：0~20
         linspace(0,20,size(q_1,1)), ...   % y 轴：0~20
         q_1);          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
colormap(jet);            % 可选：换个颜色映射
 title('\chi_2(x,y,25)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)



 q_2 = q(:,:,501);
% 
 figure(15);
imagesc( linspace(0,20,size(q_2,2)), ...   % x 轴：0~20
         linspace(0,20,size(q_2,1)), ...   % y 轴：0~20
         q_2);          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
colormap(jet);            % 可选：换个颜色映射
 title('\chi_2(x,y,50)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)









 q_final = q(:,:,1);
% 
 figure(16);
imagesc( linspace(0,20,size(q_final,2)), ...   % x 轴：0~20
         linspace(0,20,size(q_final,1)), ...   % y 轴：0~20
         q_final );          % 用颜色表示数值大小
 axis image                % 轴比例相等
 colorbar;                 % 显示色标
colormap(jet);            % 可选：换个颜色映射
 title('\chi_2(x,y,100)');
 xlabel('x');
 ylabel('y');
set(gca,'FontSize',20)




Q_5 = zeros(2001,1);
% 逐层积分
for k = 1:2001
    Q_5(k) = h*h * sum(q(2:L,2:L,k),'all');
end

figure(17)
plot(0:0.05:100,Q_5,'LineWidth',3)
xlabel('t(month)')
ylabel('\int_{0}^{20}\int_0^{20}\chi_2(x,y,t)dxdy')
set(gca,'FontSize',20)

grid on
hold on




Q_6 = zeros(1001,1);
% 逐层积分
for k = 1:1001
    Q_6(k) = h*h * sum(I(2:L,2:L,k),'all');
end

figure(117)
plot(0:0.1:100,Q_6,'LineWidth',3)
xlabel('t(month)')
ylabel('\int_{0}^{20}\int_0^{20}V_1(x,y,t)dxdy')
set(gca,'FontSize',20)
grid on
legend('With two controls','FontSize',14); % 添加图例
hold on

Q_7 = zeros(1001,1);
% 逐层积分
for k = 1:1001
    Q_7(k) = h*h * sum(V(2:L,2:L,k),'all');
end

figure(118)
plot(0:0.1:100,Q_7,'LineWidth',3)
xlabel('t(month)')
ylabel('\int_{0}^{20}\int_0^{20}V_2(x,y,t)dxdy')
set(gca,'FontSize',20)
grid on
legend('With two controls','FontSize',14); % 添加图例
hold on