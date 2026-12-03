% Independent MATLAB teaching example, 2 Tx x 2 Rx, one bit/channel use.
% Published CSVs use the Python implementation. This small run uses its own RNG.
rng(42);
nFrames = 4000;
nData = 64;
snrDb = 3;
N0 = 10^(-snrDb/10);              % total transmitted energy per use = 1
P4 = repmat(eye(2),1,2);          % four slots; one antenna transmits per slot
P8 = repmat(eye(2),1,4);          % eight slots for either single-ended scheme
noise = @(a,b) sqrt(N0/2)*(randn(a,b)+1i*randn(a,b));
count = zeros(1,4);
for frame = 1:nFrames
    H = (randn(2,2)+1i*randn(2,2))/sqrt(2);
    bits = randi([0 1],1,nData);
    symbols = 2*bits-1;
    s1 = symbols(1:2:end);
    s2 = symbols(2:2:end);
    W = noise(2,nData);
    % Reverse TDD channel is H.' before receiver transposition.
    Htx = ((H.'*P4 + noise(2,4))*P4'/2).';
    Hline = ((H.'*P8 + noise(2,8))*P8'/4).';
    Hrx = (H*P8 + noise(2,8))*P8'/4;
    X=zeros(2,nData);
    X(:,1:2:end)=[s1;s2]/sqrt(2);
    X(:,2:2:end)=[-conj(s2);conj(s1)]/sqrt(2);
    Y=H*X+W;
    z1=Hrx(:,1)'*Y(:,1:2:end)+Hrx(:,2).'*conj(Y(:,2:2:end));
    z2=Hrx(:,2)'*Y(:,1:2:end)-Hrx(:,1).'*conj(Y(:,2:2:end));
    decoded=reshape([real(z1)>=0;real(z2)>=0],1,[]);
    count(1)=count(1)+nnz(decoded~=bits);
    % Tx-only STLC. Each row of Hline describes one receive antenna.
    h1=Hline(1,:)'; h2=Hline(2,:)';
    X(:,1:2:end)=(h1*s1+h2*conj(s2))/norm(Hline,'fro');
    X(:,2:2:end)=(h2*conj(s1)-h1*s2)/norm(Hline,'fro');
    Y=H*X+W;
    z1=Y(1,1:2:end)+conj(Y(2,2:2:end));
    z2=conj(Y(2,1:2:end))-Y(1,2:2:end);
    decoded=reshape([real(z1)>=0;real(z2)>=0],1,[]);
    count(2)=count(2)+nnz(decoded~=bits);
    % Graph codebook: two nodes, four phase options on the single edge.
    book=[eye(2),[ones(1,4);1,1i,-1,-1i]/sqrt(2)];
    [~,idx]=max(sum(abs(Htx*book).^2,1));
    [~,~,V]=svd(Htx);
    selected=[book(:,idx),V(:,1)];
    pnoise=noise(2,4);
    for mode=1:2
        g=H*selected(:,mode);
        % Same unit-energy beam transmitted in four forward pilot slots.
        ghat=mean(g*ones(1,4)+pnoise,2);
        Y=g*symbols+W;
        decoded=real(ghat'*Y)>=0;
        count(mode+2)=count(mode+2)+nnz(decoded~=bits);
    end
end
names=["STBC","STLC","Graph beam","SVD beam"];
for k=1:4
    fprintf('%s   %d errors / %d bits   BER %.6g\n',names(k),count(k),nData*nFrames,count(k)/(nData*nFrames));
end
