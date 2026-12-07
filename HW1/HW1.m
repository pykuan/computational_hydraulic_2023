x_=linspace(0,10,100);
y=exp(x_);

dx=0.01; %del_x大小
xa=zeros;
xc=zeros;
fa=zeros;
fc=zeros;
ya=zeros;
yb=zeros;
yc=zeros;
fa(1),fc(1),ya(1),yb(1),yc(1)=exp(0);

i=2;
j=2;
while max(xa)<10
    xa(i)=xa(i-1)+dx;
    xc(j)=xc(j-1)+dx/2;
    xc(j+1)=xc(j)+dx/2;

    fa(i)=exp(xa(i));
    fc(j)=exp(xc(j));
    fc(j+1)=exp(xc(j+1));

    ya(i)=ya(i-1)+dx*fa(i-1);
    yb(i)=yb(i-1)+dx*(fa(i)+fa(i-1))/2;
    yc(i)=yc(i-1)+dx*(fc(j-1)+4*fc(j)+fc(j+1))/6;

    i=i+1;
    j=j+2;
end

plot(x_,y,'Color','#000000')
hold on
plot(xa,ya,'-')
plot(xa,yb,'-')
plot(xa,yc,'-')
legend('exp(x)','長條圖','梯形法','Simpsons rule',Location='best');  