function [ traj, final_mu, final_sigma, final_tij, final_BIC ] = basicHMM(y, mu, Tij)
% I am trying to make more modular code. This is the most basic HMM. All it
% needs is:
%    --> y data (usually force, do not filter unless it is non-Markovian in
% which case DOWN SAMPLE without introducing correlation). Check for
% non-Markovian data based on the aurocorrelation time of the instrument.
%    --> mu values, generate however you like in the calling code.
%    --> probability matrix Tij (square matrix same length as mu).

% the mu and Tij are initial guesses and will be updated during fitting.

% it returns all the final parameters fo the fit. traj is the assigned
% state trajectory of y

% LA_pyHMM2 is also a kind of basic HMM but this is even more modular. it
% literally only does a fit. pyHMM2 generates different Tij matrices.

% Lisa, November 16, 2016

%pyversion('/Users/Lisa/miniconda3/bin/python'); only need this line the
%first time run the code per session


py.importlib.import_module('hmmlearn');

num_states=length(mu);

%% make the inputs into nice python variables.
initTij = reshape(Tij', 1, []); % Python needs a 1xN array just to be annoying

pyTij = py.numpy.reshape(py.numpy.array(initTij), [num_states, num_states]);
pyGuess = py.numpy.reshape(py.numpy.array(mu), [num_states, 1]);

%% go into python HMM library and do the fitting
pyF = py.numpy.reshape(py.numpy.array(y), [-1,1]); % make data into a python array
model = py.hmmlearn.hmm.GaussianHMM(py.int(num_states)); %basically initializing model
py.setattr(model, 'init_params', 'cs'); % string should be combination
% of mtcs (means, transition matrix, covariance, and start probability)- leave out
% the ones you want to set manually. This script sets means (mu) and
% transitions (Tij)
py.setattr(model, 'means_', pyGuess);
py.setattr(model, 'transmat_', pyTij);

model.fit(pyF); % training the model; will update model variable.

% decode and predict both find state trajectory but decode also returns the
% log-likelihood. it is in a cell, as entries 1 and 2
decoded = model.decode(pyF);

%% extract the information we need
traj = double(py.array.array('i', decoded{2}));

final_mu = double(py.array.array('f', py.getattr(model, 'means_')));
final_sigma = double(py.array.array('f', py.getattr(model, 'covars_')));
temp = py.getattr(model, 'transmat_');
trans = double(py.array.array('f', py.numpy.ravel(temp))); %makes a linear array of [row1 row2 etc]
final_tij= reshape(trans, [num_states, num_states])'; %makes a square array again

%log-likelihood of model:
logL = decoded{1}; % the "score" function returns a slightly different value, this is more applicable.
final_BIC = -2*logL + (num_states.^2+num_states)*log(length(y));

end

