# Cosserat Force Field Components

This directory contains the implementation of force fields for the Cosserat beam model, organized for maintainability and clarity.

## Directory Structure

```
.
├── standard/          # Standard implementation
├── experimental/      # Components under development
├── archive/           # Deprecated components
├── docs/              # Documentation
│   ├── api/           # API documentation
│   ├── design/        # Design documents
│   └── implementation/# Implementation details
└── maintain.sh        # Maintenance script
```

## Components

### Core Components
- `BeamHookeLawForceField`: Standard implementation for general use

### Experimental
- `CosseratInternalActuation`: Internal actuation component (under development)

## Development

### Contributing
1. Follow the established directory structure
2. Update documentation appropriately
3. Add tests for new features
4. Use experimental/ for work in progress

## License
See individual component files for license information.
