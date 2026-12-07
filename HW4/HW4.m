u=zeros(2001,1001);
x_space=linspace(0,20,2001);

%u(x,0)
for n=1
    for i=1:501
        u(i,n)=1;
    end

    for i=502:751
        u(i,n)=1+(i-502)/249*4;
    end

    for i=752:1001
        u(i,n)=5-(i-751)/249*4;
    end

    for i=1002:2001
        u(i,n)=1;
    end
end

%中央差分
for n=2:1001
    for i=2:2000
        u(i,n)=MacCormack(u(i-1,n-1),u(i,n-1),u(i+1,n-1));
    end
    for i=1
     u(i,n)=u(i,n-1);
    end
    for i=2000
     u(i,n)=u(i,n-1);
    end
end

%影片
video=VideoWriter('MacCormack','MPEG-4');
video.FrameRate=30;
open(video);
tic
for n=1:1001
    plot(x_space,u(:,n))
    title(0.01*(n-1))
    drawnow
    frame=getframe(gcf);
    writeVideo(video,frame);
end
toc
close(video);


%中央差分
function f=MacCormack(u1,u2,u3)
    f=0.5*(u2+predictor(u2,u3)-0.5*(predictor(u2,u3)-predictor(u1,u2)));
    function p=predictor(A,B)
        p=A-0.5*(B-A);
    end
end

