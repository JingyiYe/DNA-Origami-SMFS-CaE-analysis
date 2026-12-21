function [rates, N, CI, doubleEx] = LA_hmm_lifetimes_n_v2(force_path, n)
% this code takes in the force path(state trajectory) from the HMM, loops 
% through and finds the lifetimes, and then finds the distributions and 
% fits them. It needs a HMM state assignment array.

% Lisa, 8/12/15

% modified for >2 states on 3/1/16. n = number of states.
% Assuming your HMM fits well you will get only single exponentials out.
% If n>2, each state will be a single exponential where ki = sum(kij)
% kij = ki*Nij/Ni where Ni is all transitions out of i and Nij is
% number of transitions from i to j.

%% loop through and find the lifetimes.

doubleEx=zeros(n,1);
count  = 0;
start = 1;
prev_state = force_path(1); %setting initial state
tau = cell(n,1);
states = zeros(n,1);
%rates = cell(n, 1); %this was done because if double exponential, have two
%rates so need a cell, not a 1D array. But it is easier to handle in an
%array, and we don't want >1 exponential anyway.
rates = zeros(n, 1);
CI = zeros(n,2); % 95% confidence interval for the fitted rate

hz=2500;
N = zeros(n, n); % observed transitions from i-> j (diagonal will be zero; 
% if counted the diagonal I guess we would get the un-normalized transition matrix)

if min(force_path)==0
    % if trajectory is just 0, 1, 2, ..n-1 then do this simple assignment
    states = 0:n-1;
else
    temp_path = force_path; %don't want to write over the trajectory, using temporary path instead
    for i = 1:n
        % If trajectory has the mu values, domore complicated thing of
        % finding the max state then finding the next max state
        states(n+1-i) = max(temp_path);
        temp_path(temp_path==max(temp_path))=0; %reset max values to 0, find new max
    end
end
for i = 1:n
    tau{i}=zeros(); %need to initialize tau cells to be an array
end

for i=1:length(force_path)
    if force_path(i) == prev_state
        count = count+1;
    else
        j = find(states == prev_state);
        k = find(states == force_path(i));
        tau{j} = [tau{j}; (count-start)/hz];       
        start = count+1;
        count = count+1;
        prev_state = force_path(i);
        N(j,k) = N(j,k)+1; % we have observed a transition from j to k
    end
end
j = find(states == prev_state); %need to count the last state outside the loop
tau{j} = [tau{j}; (count-start)/hz];

%% bin-free fitting through the empirical cumulative distibution function.

cdfn = cell(n, 1); %cumulative distribution functions for n states
t = cell(n,1); %the x coordinates for ecdf
for i = 1:n
    if length(tau{i})>5 % need at least 5 observed lifetimes to try to fit it.
        [cdfn{i}, t{i}] = ecdf(tau{i});
    end
end


%% fitting the ECDFs
single=fittype('1-exp(-k.*x)');
double = fittype('1 - a.*exp(-k1.*x)-(1-a).*exp(-k2.*x)');

options1 = fitoptions(single);
options1.Lower = 0;
options1.StartPoint = rand;

options2 = fitoptions(double); %setting lower and upper bounds for the floating variables
options2.Lower = [0 0 0]; 
options2.Upper = [1 Inf Inf];
options2.StartPoint = rand(1, 3); % this is between 0 and 1, but shouldn't bias too much.

fit1=cell(n,1); % single exponential fits
gof1=cell(n,1);
fit2 = cell(n,1); %double exponential fits
gof2=cell(n,1);

for i = 1:n
    if length(t{i})>5 % need at least 5 observed lifetimes to try to fit it.
        [fit1{i}, gof1{i}] = fit(t{i}, cdfn{i}, single, options1); %gof is "goodness of fit"
        [fit2{i}, gof2{i}] = fit(t{i}, cdfn{i}, double, options2);
        %call the paramters by doing fit1(i).k1 etc
        
%% plotting the distributions (useful but not needed if not testing/making
        %figures)
           % figure;
           % plot(t{i}, cdfn{i}, '.b');
           % hold on
           % plot(t{i}, fit1{i}(t{i}), 'r');
           % plot(t{i}, fit2{i}(t{i}), 'g');
           % set(gca, 'FontSize', 16, 'FontWeight', 'bold')
           % xlabel('Lifetime (s)  ')
           % ylabel('Cumulative Probability  ')
           % title(['Cumulative distribution of lifetimes for state ', num2str(i), '   '])

%% plotting the distributions as linear fits. 
% could be useful for simplifying fit of single exp, but does not simplify fit of double exp
%             figure;
%             plot(t{i}(1:end-1), log(1-cdfn{i}(1:end-1)), '.b');
%             set(gca, 'FontSize', 16, 'FontWeight', 'bold')
%             xlabel('Lifetime (s)  ')
%             ylabel('log of 1- Cumulative Probability  ')
%             title(['log of 1-Cumulative distribution of lifetimes for state ', num2str(i), '   '])
 
%% check if double exp.
        if gof1{i}.adjrsquare >= gof2{i}.adjrsquare
            result = ['Single exponential fit is better for state ', num2str(i)];
             disp(result)
            %        rates{i} = fit1{i}.k;
        else
            result = ['Double exponential fit is better for state ', num2str(i)];
             disp(result)
            doubleEx(i)=1;
            
%             figure; %show the plot to see how egregious the double exponential is.
%             plot(t{i}, cdfn{i}, '.b');
%             hold on
%             plot(t{i}, fit1{i}(t{i}), 'r');
%             plot(t{i}, fit2{i}(t{i}), 'g');
%             set(gca, 'FontSize', 16, 'FontWeight', 'bold')
%             xlabel('Lifetime (s)  ')
%             ylabel('Cumulative Probability  ')
%             title(['Cumulative distribution of lifetimes for state ', num2str(i), '   '])

            %        rates{i} = [fit2{i}.a, fit2{i}.k1, fit2{i}.k2];
        end
        
        rates(i) = fit1{i}.k; % only want single exp fits right now, but still
        % leave in both fits to check that HMM is doing ok.
        CI(i, :) = confint(fit1{i}); %get the 95% confidence interval
        
    else
        rates(i) = 0; % if don't have 5 observed events, the event 
        % "doesn't happen" (or at least not often enough to quantify)
    end
end

end

