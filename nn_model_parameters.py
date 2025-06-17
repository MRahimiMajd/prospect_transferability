
parameters = {
    'N': {
        'trait_list': ['N'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.0005,
        'weight_decay': 0.001,
        'layers': [512,256,128,64],
        'step_size': 10,
        'gamma': 0.95
    },
    'N-CHL-EWT': {
        'trait_list': ['N', 'CHL', 'EWT'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.0005,
        'weight_decay': 0.001,
        'layers': [512,256,128,64],
        'step_size': 10,
        'gamma': 0.95
    },
    
    'CHL': {
        'trait_list': ['CHL'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.0005,
        'weight_decay': 0.001,
        'layers': [512,256,128,64],
        'step_size': 10,
        'gamma': 0.95
    },
    'EWT': {
        'trait_list': ['EWT'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.0005,
        'weight_decay': 0.001,
        'layers': [512,256,128,64],
        'step_size': 10,
        'gamma': 0.95
    }, 
    'LMA': {
        'trait_list': ['LMA'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.0005,
        'weight_decay': 0.005,
        'layers': [512,256,128,64], 
        'step_size': 10,
        'gamma': 0.95
    },
    'CAR': {
        'trait_list': ['CAR'],
         'batch_size': 128,
         'epochs': 501,
         'start_lr': 0.001,
         'weight_decay': 0.00005,
         'layers': [512,256,128,64],
         'step_size': 10,
         'gamma': 0.95
    },
    'ANT': {
        'trait_list': ['ANT'],
        'batch_size': 128,
        'epochs': 501,
        'start_lr': 0.001,
        'weight_decay': 0.00001,
        'layers': [512,256,128,64],
        'step_size': 10,
        'gamma': 0.95
    }
}