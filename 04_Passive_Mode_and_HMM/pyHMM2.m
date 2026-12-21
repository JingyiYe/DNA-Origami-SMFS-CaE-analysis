function [mu, sigma, trajectory, BIC, Tij] = LA_pyHMM2(force, num_states, diagonal_bias)
%% this function will implement the python HMMlearn library to analyze
% passive data

% it is different from LA_pyHMM in that it is designed to be called from
% within a loop, rather than a stand-alone function. This should allow for
% testing different numbers of states to find the optimum fit, without 
% having to do a bunch of modifications to the python part.

% the states are seeded equally along the range of data and the transition
% matrix is seeded diagonal-heavy. The transition matrix is biased along
% the diagonal by the "diagonal_bias" variable, which is subtracted from 1
% (use small numbers, like 0.1, 0.01, etc)

% the function needs _split.mat files which have been cropped to one trap
% position. It runs the python script through a matlab shell.

% Lisa, April 19, 2016

%pyversion('/Users/Lisa/miniconda3/bin/python'); only need this line the
%first time run the code per session

%% initialize variables
py.importlib.import_module('hmmlearn');

highForce = max(force);
lowForce = min(force);
interval = (highForce-lowForce)/(num_states+1); 
%spacing the initial guesses equally within the range of data

% set initial mu values (will change during optimization)- spacing them out
% initially should help prevent fitting two close states (i.e. in the noise)
guess_mu = lowForce+interval:interval:highForce-interval;
pyGuess = py.numpy.reshape(py.numpy.array(guess_mu), [num_states, 1]);

initTij = (1-diagonal_bias)*eye(num_states);
initTij(initTij ==0) = diagonal_bias/(num_states-1); % set the zeros
    % (off-diagonal elements) to remaining bias (every row should sum to 1)

% did this to try an asymmetric Tij matrix.
%if num_states==3
%     initTij(1,2) = diagonal_bias/2;
%     initTij(1,3) = diagonal_bias/2;
%     initTij(2, 1) = diagonal_bias;
%     initTij(3, 1) = diagonal_bias;
% else
%     initTij(initTij ==0) = diagonal_bias/(num_states-1); % set the zeros
%     % (off-diagonal elements) to remaining bias (every row should sum to 1)
% end
% initTij=initTij'; %when it reshapes it combines differently than I
% thought? so transpose first if not symmetric.

% initTij = [0.9 0.05 0.05; 0.0005 0.9995 0; 0.1 0 0.9]'; %testing

initTij = reshape(initTij, 1, []); % Python needs a 1xN array just to be annoying
pyTij = py.numpy.reshape(py.numpy.array(initTij), [num_states, num_states]);


%% go into python HMM library and do the fitting 
pyF = py.numpy.reshape(py.numpy.array(force), [-1,1]); % make data into a python array
model = py.hmmlearn.hmm.GaussianHMM(py.int(num_states)); %basically initializing model
py.setattr(model, 'init_params', 'cs'); % string should be combination
% of mtcs (means, transition matrix, covariance, and start probability)- leave out
% the ones you want to set manually.
py.setattr(model, 'means_', pyGuess);
py.setattr(model, 'transmat_', pyTij);

model.fit(pyF); % training the model; will update model variable.

% pred = model.predict(pyF); % the predicted path for the data with the model parameters.

% decode and predict both find state trajectory but decode also returns the
% log-likelihood. it is in a cell, as entries 1 and 2
decoded = model.decode(pyF);

%% extract the information we need
% trajectory = double(py.array.array('i', pred)); % convert the python array to a matlab array.
trajectory = double(py.array.array('i', decoded{2}));

mu = double(py.array.array('f', py.getattr(model, 'means_')));
sigma = double(py.array.array('f', py.getattr(model, 'covars_')));
temp = py.getattr(model, 'transmat_');
trans = double(py.array.array('f', py.numpy.ravel(temp))); %makes a linear array of [row1 row2 etc]
Tij= reshape(trans, [num_states, num_states])'; %makes a square array again

%logL = model.score(pyF); %log-likelihood of model
logL = decoded{1}; % the "score" function returns a slightly different value, this is more applicable.


BIC = -2*logL + (num_states.^2+num_states)*log(length(force));
% 
% figure
% plot(force)
% hold on
% plot(mu(round(trajectory+1)), 'r');
% plot(mu(round(trajectory2+1)), 'g');

end