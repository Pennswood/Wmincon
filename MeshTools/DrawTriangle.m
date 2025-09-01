function DrawTriangle(X,Y,Z,c)
    if nargin<4
        c='k';
    end
    if nargin<3
        Z=zeros(size(X));
    end
%     plot3(X,Y,Z,'ko','MarkerSize',8,'MarkerFaceColor',c);
    hold on;
    %order points for line
    X=[X(1),X(2),X(3),X(1)];
    Y=[Y(1),Y(2),Y(3),Y(1)];
    Z=[Z(1),Z(2),Z(3),Z(1)];
    line(X,Y,Z,'Color',c,'LineWidth',2.5);
    hold on;
%     for i=1:3
%         line([X(i),X(4),X(i+4)],[Y(i),Y(4),Y(i+4)],[Z(i),Z(4),Z(i+4)],'Color',c,'LineWidth',2);
%         hold on;
%     end
end