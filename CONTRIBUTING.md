# Contributing to PubMed Gene Network Analysis

Thank you for your interest in contributing! This document provides guidelines for contributing to the project.

## How to Contribute

### Reporting Bugs

If you find a bug, please create an issue with:
- A clear, descriptive title
- Steps to reproduce the issue
- Expected vs. actual behavior
- Your environment (Python version, OS, etc.)
- Relevant log output or error messages

### Suggesting Enhancements

Enhancement suggestions are welcome! Please include:
- A clear description of the feature
- Why this feature would be useful
- Example usage or use cases
- Any implementation ideas you have

### Code Contributions

1. **Fork the repository** and create a new branch for your feature or fix
2. **Follow the existing code style**:
   - Use meaningful variable and function names
   - Add docstrings to functions
   - Follow PEP 8 style guidelines
   - Keep functions focused and modular
3. **Test your changes**:
   - Ensure existing functionality still works
   - Test with different parameters and edge cases
   - Verify database operations don't corrupt data
4. **Document your changes**:
   - Update relevant documentation files
   - Add comments for complex logic
   - Update README if adding new features
5. **Submit a pull request** with:
   - Clear description of what changed and why
   - Reference to any related issues
   - Testing performed

## Development Guidelines

### Code Style

- Use Python 3.6+ compatible syntax
- Prefer standard library over external dependencies
- Use type hints where helpful (typing module)
- Keep SQL queries readable with proper formatting
- Handle errors gracefully with informative messages

### Database Operations

- Always use parameterized queries (prevent SQL injection)
- Create indexes for frequently queried fields
- Use transactions for bulk inserts
- Close database connections properly
- Document database schema changes

### Performance Considerations

- Profile code for bottlenecks on large datasets
- Use batch operations where possible
- Minimize redundant database queries
- Consider memory usage for large networks
- Add progress indicators for long-running operations

### Documentation

- Update docstrings when changing function signatures
- Keep README in sync with new features
- Document parameter choices and their effects
- Provide examples for new functionality
- Update CHANGELOG for user-visible changes

## Testing

While we don't currently have a formal test suite, please verify:
- Database setup completes successfully
- Network generation works for various parameters
- Visualization outputs are correct
- No crashes on edge cases (empty results, invalid inputs)
- Memory usage is reasonable

## Areas for Contribution

Current areas where contributions would be especially valuable:

### High Priority
- Formal test suite with pytest
- Performance optimization for large networks
- Better error messages and input validation
- Support for additional output formats
- Memory-efficient processing for huge datasets

### Medium Priority
- Additional network metrics (centrality, clustering, etc.)
- Multi-MeSH term queries
- Batch processing scripts
- Alternative visualization options
- Network comparison tools

### Documentation
- Tutorial notebooks (Jupyter)
- Video walkthroughs
- More example use cases
- API documentation
- Troubleshooting guide

## Code Review Process

All contributions go through code review to ensure:
- Code quality and consistency
- Documentation is clear
- No security issues
- Performance is acceptable
- Functionality works as expected

## Questions?

If you have questions about contributing, feel free to:
- Open an issue for discussion
- Comment on existing issues
- Reach out to maintainers

## Recognition

Contributors will be acknowledged in:
- CONTRIBUTORS.md file
- Release notes for significant contributions
- Citation information if applicable

Thank you for helping improve this tool!
