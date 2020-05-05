from setuptools import setup, find_packages

from os import path
this_directory = path.abspath(path.dirname(__file__))
with open(path.join(this_directory, 'README.md'), encoding='utf-8') as f:
    long_description = f.read()

setup(name='human_chrom_alias',
      version='1.0',
      description='Convert between equivalent aliases of chromosome names (within a single assembly)',
      long_description=long_description,
      long_description_content_type='text/markdown',
      url='https://bitbucket.org/bpow/human_chrom_alias',
      author='Bradford Powell',
      author_email='bpow@drpowell.org',
      license='MIT',
      packages=find_packages(),
      entry_points={
          'console_scripts': ['human_chrom_alias = human_chrom_alias.human_chrom_alias:main']
      },
      package_data={'': ['data/*']},
      zip_safe=False)
