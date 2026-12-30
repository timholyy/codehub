from .user import users
from .utils import *
from scriptmanager.server import CUR_SERVER, ALL_SERVER
import sys, os, stat, json, shutil, re, logging#, pexpect
#from configparser import RawConfigParser

CATEGORY_CFG  = 'category.json'
SCRIPT_CFG = 'script.json'
SCRIPT_TYPE ={'perlScript'     : '.pl', 
              'perlPackage'    : '.pm',
              'pythonScript'   : '.py',
              'pythonPackage'  : '.py',
              'shellScript'    : '.sh', 
              'rScript'        : '.r'}

SCRIPT_CFG_CONTENT={
    "main":{
        "name":"",
        "version":"",
        "scriptType":"",
        "category":"",
        "provider":"",
        "tag":[],
        "description":"",
        "updateDescription":"",
        "dependency":{},
        "pathInEnv":{},
        "package":{},
    }
}

#scriptLogger is the child of ScriptManager logger
scriptLogger = logging.getLogger("ScriptManager.script")

class Category(object) :
    """Class for category in ScriptManager."""

    def __init__(self, path, scripts={}) :
        if not os.path.exists(os.path.join(path, CATEGORY_CFG)) :
            raise Exception("Can't find " + CATEGORY_CFG  + " under " + path)
        self.cfgPath     = os.path.join(path, CATEGORY_CFG)

        """self.cfg         = RawConfigParser(dict_type=MultiOrderedDict, strict=False, empty_lines_in_values=False)

        # default configparser will transform sections and options to lower case,
        # cfg.optionxform = lambda option: option let configparser return the origin sections and options
        self.cfg.optionxform = lambda option: option
        self.cfg.read(self.cfgPath, encoding="utf-8")"""

        self.cfg         = parseJson(self.cfgPath)
        self.name        = self.getConfigVal('name')
        self.description = self.getConfigVal('description')
        self.scripts     = {}

        for scriptName in scripts:
            self.scripts[scriptName]        = Script( os.path.join(path, scriptName) )
            self.scripts[scriptName].latest = True

    def addScript(self, script) :
        """Add script to category."""
        self.scripts[script.name] = script

    def getConfigVal(self, option, section='main', blank=False) :
        #value = self.cfg.get(section, option)
        value = self.cfg.get(section).get(option)
        if not blank and not value :
            raise Exception('The key %s of %s in %s should not be blank!' %(option, section, self.cfgPath))
        return value

    def updateCfg(self) :
        """update config of script."""
        """with open(self.cfgPath, 'w') as configfile:
            self.cfg.write(configfile)"""
        writeJson(self.cfg, self.cfgPath)


class Script(object) :
    """Class for script in ScriptManager."""

    def __init__(self, path, **args) :
        if not os.path.exists(path + '/' + SCRIPT_CFG) :
            raise Exception("Can't find " + SCRIPT_CFG  + " under " + path)

        self.cfgPath        = os.path.join(path, SCRIPT_CFG)
        """self.cfg            = configparser.ConfigParser()

        # default configparser will transform sections and options to lower case,
        # cfg.optionxform = lambda option: option let configparser return the origin sections and options
        self.cfg.optionxform = lambda option: option
        self.cfg.read(self.cfgPath, encoding="utf-8")"""

        self.cfg            = parseJson(self.cfgPath)
        self.name           = self.getConfigVal('name')
        self.version        = self.getConfigVal('version')
        self.majorVerNum, self.minorVerNum, self.revisionNum = self.parseVersion()
        self.latest         = False

        self.provider       = users.getUser(self.getConfigVal('provider')) #return an user object
        self.category       = self.getConfigVal('category')
        self.scriptType     = self.getConfigVal('scriptType')

        self.tag            = self.getConfigVal('tag')
        #self.tag            = tag.split(',') if tag else []
        self.description    = self.getConfigVal('description', blank=True)
        self.updateDescription  = self.getConfigVal('updateDescription', blank=True)

        self.dependency     = self.getConfigVal('dependency')
        self.pathInEnv      = self.getConfigVal('pathInEnv')
        self.package        = self.getConfigVal('package')
        #self.parseDependency(self.getConfigVal('dependency', blank=True))
        #self.parsePathInEnv(self.getConfigVal('pathInEnv', blank=True))

        self.path           = path
        self.mainScriptName = self.name + SCRIPT_TYPE[self.scriptType]
        self.mainScriptPath = os.path.join(self.path, self.mainScriptName)

    def __cmp__(self, other) :
        """Compare the version of two scripts. """
        if self.category != other.category or self.name != other.name : 
            raise Exception("The two versions to be compared isn't the same script!")
        if   self.majorVerNum < other.majorVerNum : return -1
        elif self.majorVerNum > other.majorVerNum : return 1
        elif self.minorVerNum < other.minorVerNum : return -1
        elif self.minorVerNum > other.minorVerNum : return 1
        elif self.revisionNum < other.revisionNum : return -1
        elif self.revisionNum > other.revisionNum : return 1
        else : return 0

    def __eq__(self, other) :
        """Compare the version of two scripts. """
        return self.category==other.category \
           and self.name == other.name \
           and self.majorVerNum == other.majorVerNum \
           and self.minorVerNum == other.minorVerNum \
           and self.revisionNum == other.revisionNum 

    def __le__(self, other) :
        """Compare the version of two scripts. """
        if self.category != other.category or self.name != other.name :
            raise Exception("The two versions to be compared isn't the same script!")
        if   self.majorVerNum < other.majorVerNum : return True
        elif self.majorVerNum > other.majorVerNum : return False
        elif self.minorVerNum < other.minorVerNum : return True
        elif self.minorVerNum > other.minorVerNum : return False
        elif self.revisionNum < other.revisionNum : return True
        elif self.revisionNum > other.revisionNum : return False
        else : return True

    def updatePath(self):
        """update some attributes about path."""
        if self.latest:
            self.path           = os.path.join(LIB_DIR, self.category, self.name)
            self.cfgPath        = os.path.join(self.path, SCRIPT_CFG)
            self.mainScriptName = self.name + SCRIPT_TYPE[self.scriptType]
            self.mainScriptPath = os.path.join(self.path, self.mainScriptName)
        else:
            self.path           = os.path.join(OLD_VER_DIR, self.category, self.name, self.version)
            self.cfgPath        = os.path.join(self.path, SCRIPT_CFG)
            self.mainScriptName = self.name + SCRIPT_TYPE[self.scriptType]
            self.mainScriptPath = os.path.join(self.path, self.mainScriptName)

    def checkPathInEnv(self):
        """check PathInEnv in env."""
        paths = os.getenv('PATH', '')

        notFind = {}
        if CUR_SERVER not in self.pathInEnv: return notFind
        for name in self.pathInEnv[CUR_SERVER]:
            if os.path.exists(self.pathInEnv[CUR_SERVER][name]):
                continue
            flag = False
            for path in paths.split(':'):
                if os.path.exists(os.path.join(path, self.pathInEnv[CUR_SERVER][name])):
                    flag = True
                    break

            if not flag : notFind[name] = self.pathInEnv[CUR_SERVER][name]

        return notFind
        

    def getConfigVal(self, option, section='main', blank=False) :
        #value = self.cfg.get(section, option)
        value = self.cfg.get(section).get(option)
        if not blank:
            if isinstance(value, str) and not value :
                raise Exception('The key %s of %s in %s should not be blank!' %(option, section, self.cfgPath))
        return value
   
    def info(self):
        """print information of self"""
        s="""
----- Main Script -----
Name              : %s
Version           : %s
Category          : %s
ScriptType        : %s
Provider          : %s
Path              : %s
Tag               : %s
Description       : %s
UpdateDescription : %s

""" %(self.name, self.version, self.category, self.scriptType,
                    self.provider.name, self.mainScriptPath, ', '.join(self.tag), self.description, self.updateDescription )

        for d in self.dependency:
            s = s + """Dependency  : %s (%s)\n""" %( d, ', '.join(self.dependency[d]) if isinstance(self.dependency[d], list) else self.dependency[d])

        s = s + '\n'
        for server in ALL_SERVER:
            for p in self.pathInEnv[server]:
                s = s + """PathInEnv(%s) : %s (%s)\n""" %( server, p, self.pathInEnv[server][p] )

        s = s + '\n'
        for p in self.package:
            s = s + """%s Package : %s\n""" %(p, ','.join(self.package[p] ))
        return s

 
    def oldVersions(self, versions=None) :
        """return old version script objects of this script. Versions can be a string or a list"""
        oldVersions = []
        if not os.path.exists(os.path.join(OLD_VER_DIR, self.category, self.name)): return []

        for d in os.listdir(os.path.join(OLD_VER_DIR, self.category, self.name)):
            if os.path.isdir(os.path.join(OLD_VER_DIR, self.category, self.name, d)):
                script = Script(os.path.join(OLD_VER_DIR, self.category, self.name, d))
                script.path = os.path.join(OLD_VER_DIR, script.category, script.name, script.version)
                script.mainScriptName = script.name + SCRIPT_TYPE[script.scriptType]
                script.mainScriptPath = os.path.join(script.path, script.mainScriptName)
                if isinstance(versions, str) and script.version == versions:
                    return script
                elif not versions or (isinstance(versions, (list, tuple)) and script.version in versions):
                    oldVersions.append(script)

        if isinstance(versions, (list, tuple)) and not len(oldVersions) : 
            raise Exception("Can't find specified versions %s of script %s under category %s!" %(versions.join(','), script.name, script.category ))
        return sorted(oldVersions)

    def parseDependency(self, dependency) :
        """parser dependenpcy, return the dependency list."""
        if dependency:
            for d in dependency.split('\n'):
                d = re.sub(r'\s*', '', d)
                searchObj = re.search( r'([^\(\)]+)\(?([^\(\)]*)\)?', d) # search categoryName-scriptName(v1.0.0)
                if searchObj:
                    self.dependency[searchObj.group(1)] = searchObj.group(2)
                else:
                    raise Exception('Wrong dependency format: %s!' %(d))
        return self.dependency

    def parsePathInEnv(self, pathInEnv):
        """parser pathInEnv, check them in env, return the PathInEnv dict."""
        if pathInEnv:
            for p in pathInEnv.split('\n'):
                p = re.sub(r'\s*', '', p) #replace space
                searchObj = re.search( r'([^\(\)])\(?[^\(\)]\)?', p) #search example: bowtie (/path/to/bowtie) or bowtie (240:/path/to/bowtie,yz2:/path/to/bowtie)
                if searchObj:
                    self.pathInEnv[searchObj.group(1)] = searchObj.group(2)
                else:
                    raise Exception('Wrong pathInEnv format: %s!' %(p))
        return self.pathInEnv

    def parseVersion(self) :
        """parser version, return the version numbers."""
        version = self.version.lstrip('v')
        nums = []
       
        for n in version.split('.') :
            if n.isdigit() :
                nums.append(int(n))
            else :
               raise Exception('The ' + n + ' of version in '+self.cfgPath+' is not a integer!')
        if len(nums) != 3 :
            raise Exception('The length of version number in '+self.cfgPath+' is not 3!')
        return nums

    def satisfyVersionReq(self, versionReq):
        """judge if the script satisfy version requirements list in a string."""
        if isinstance(versionReq, unicode):
            if versionReq == "*":
                return True # * stands for all version is ok
            else:
                versionReq = [versionReq]
        elif not isinstance(versionReq, list):
            raise Exception("dependency version requirements %s should be string or list!" %(str(versionReq)))

        for unitReq in versionReq:
            if re.search('[^\.0-9><=&v]', unitReq): raise Exception("Wrong dependency version format %s!" %(unitReq))
            flag = True
            for singleReq in unitReq.split('&&'):
                matchObj = re.match( r'([><=]{0,2})v(\d+)\.(\d+)\.(\d+)', singleReq)
                if not matchObj: raise Exception("Wrong dependency version format %!" %(versionReq)) 

                s = ''
                if   self.majorVerNum < int(matchObj.group(2)) : s = '<'
                elif self.majorVerNum > int(matchObj.group(2)) : s = '>'
                elif self.minorVerNum < int(matchObj.group(3)) : s = '<'
                elif self.minorVerNum > int(matchObj.group(3)) : s = '>'
                elif self.revisionNum < int(matchObj.group(4)) : s = '<'
                elif self.revisionNum > int(matchObj.group(4)) : s = '>'
                else: s = '='
                
                if not matchObj.group(1) and s == '=' : continue
                elif s not in matchObj.group(1): flag = False
            if flag: return True
        return False

    def updateCfg(self) :
        """update config of script."""
        """with open(self.cfgPath, 'w') as configfile:
            self.cfg.write(configfile)"""
        writeJson(self.cfg, self.cfgPath)

class ScriptManager(object) :
    """Class for ScriptManager."""

    def __init__(self, **args) :
        self.cfgPath = os.path.join(CFG_DIR, 'scripts.json')
        self.cfg     = parseJson(self.cfgPath)
        self.categories  = {}

        for categoryName in self.cfg.keys() :
            self.categories[categoryName] = Category( os.path.join(LIB_DIR, categoryName), self.cfg[categoryName])

    def addCategory(self, path) :
        """Add a category."""
        operator = users.validatePrivilege("add script")
        
        category = Category(path)
        if category.name in self.categories : raise Exception("Category %s exists!" %(category.name))
        self.validateCSName(category.name)

        #if categoryPath already exists, remove the directory and create a new one
        categoryPath = os.path.join(LIB_DIR, category.name)
        if os.path.exists(categoryPath):
            shutil.rmtree(categoryPath)
            scriptLogger.warning('Directory %s exists before the new category %s created, it has been removed now!' %(categoryPath, category.name))
        os.makedirs(categoryPath)
        os.makedirs(os.path.join(OLD_VER_DIR, category.name)) #create oldVersions/categoryName directory at the same time
        shutil.copy(os.path.join(path, CATEGORY_CFG), categoryPath)
        self.rChmod(categoryPath)

        self.categories[category.name] = category
        self.cfg[category.name]    = {}
        self.updateCfg()

        scriptLogger.info('%s add a new category %s.' %(operator.name, category.name))

    def addScript(self, path) :
        """Add script to ScriptManager library."""
        operator = users.validatePrivilege("add script")

        script = Script(path)
        #check
        self.validateCSName(script.name)

        self.getCategory(script.category) #check the existence of category

        if operator != script.provider :
            raise Exception("You are not the provider of the script, you can't add this script!")

        if script.scriptType not in SCRIPT_TYPE:
            raise Exception("The main script type is not supported by ScriptManager! ")

        if not os.path.exists(os.path.join(path, script.mainScriptName)):
            raise Exception("Can't find main script %s under %s! " %(script.mainScriptName, path))
            
        notFind = self.checkDependency(script)
        if len(notFind.keys()): 
            raise Exception("The following script is not found in ScriptManager, Please check: \n"+ '\n'.join(notFind["%s-%s" %(script.category, script.name)]))

        notFind = self.checkPathInEnv(script)
        if len(notFind):
            scriptLogger.warning("The following pathInEnv is not found in enviroment, Please check: \n" + 
                '\n'.join( 
                [ "%s\t%s" %(p,  ', '.join(notFind[p]) if isinstance(notFind[p], list) else notFind[p] ) for p in notFind ]) 
            )

        #add script
        oldScript = self.getScript(script.category, script.name, False)
        scriptPath = os.path.join(LIB_DIR, script.category, script.name)

        if not oldScript:
            if os.path.exists(scriptPath):
                shutil.rmtree(scriptPath)
                scriptLogger.warning('Directory %s exists before the new script %s created, it has been removed now!' %(scriptPath, script.name))
            shutil.copytree(path, scriptPath)
            self.rChmod(scriptPath)
            self.categories[script.category].scripts[script.name]=script
            self.cfg[script.category][script.name]={'mainScriptName': script.mainScriptName, 'subScript':{}}
            self.updateCfg()

            scriptLogger.info('%s add a new script %s under category %s, version %s.' %(operator.name, script.name, script.category, script.version))
        elif script <= oldScript :
            raise Exception("The version of new script is lower than or equal to the old one, please check!")

        elif not os.path.exists(scriptPath):
            scriptLogger.warning("The old version of script %s under category %s is missing!" %(script.name, script.category))

        else:
            if not os.path.exists(os.path.join(OLD_VER_DIR, script.category, script.name)):
                os.makedirs(os.path.join(OLD_VER_DIR, script.category, script.name))
            shutil.move(scriptPath, os.path.join(OLD_VER_DIR, script.category, script.name, oldScript.version))
            scriptLogger.info('Version %s of script %s under category %s is moved to old versions directory.' %(oldScript.version, script.name, script.category))
            shutil.copytree(path, scriptPath)
            self.rChmod(scriptPath)
            scriptLogger.info('%s add a new script %s under category %s, version %s.' %(operator.name, script.name, script.category, script.version))

    def checkDependency(self, script, notFind={}, recursive=False):
        """check dependency of a script."""
        notFind = {}
        for name in script.dependency.keys():
            categoryName, dScriptName = name.split('-')
            dScript = self.getScript(categoryName, dScriptName, False)
            if not dScript or not dScript.satisfyVersionReq(script.dependency[name]):
                versionReq = ', '.join(script.dependency[name]) if isinstance(script.dependency[name], list) else script.dependency[name]
                notFind.setdefault("%s-%s" %(script.category, script.name), []).append("%s (%s)" %(name, versionReq))
            elif recursive and "%s-%s" %(dScript.category, dScript.name) not in notFind:
                self.checkDependency(dScript, notFind=notFind, recursive=recursive)
        return notFind

    def checkPathInEnv(self, script, notFind=None, recursive=False):
        """check dependency of a script."""
        n = script.checkPathInEnv()
        if not notFind: notFind = {}
        for name in n:
            notFind["%s\t%s" %(name, n[name])] = "%s-%s" %(script.category, script.name)
        if recursive:
            for name in script.dependency.keys():
                if name not in notFind.values():
                    categoryName, dScriptName = name.split('-')
                    dScript = self.getScript(categoryName, dScriptName, False)
                    if dScript and dScript.satisfyVersionReq(script.dependency[name]):
                        self.checkPathInEnv(dScript, notFind=notFind, recursive=recursive)
        return notFind

    def rChmod(self, path):
        """recursively change mode of path to 777 in ScriptManager."""
        os.chmod(path, stat.S_IRWXO+stat.S_IRWXG+stat.S_IRWXU)
        if os.path.isdir(path):
            for root, dirs, files in os.walk(path):  
                for filename in files:  
                    os.chmod(os.path.join(root, filename), stat.S_IRWXO+stat.S_IRWXG+stat.S_IRWXU)  
                for dirname in dirs:  
                    os.chmod(os.path.join(root, dirname), stat.S_IRWXO+stat.S_IRWXG+stat.S_IRWXU)

    def getCategory(self, name, errExit=True) :
        """Get category object in ScriptManager."""
        if name not in self.cfg.keys():
            if errExit:
                raise Exception("Category %s doesn't exist in ScriptManager!" %(name))
            else:
                return None
        return self.categories[name]

    def getScript(self, categoryName, scriptName, errExit=True) :
        """Get script object in ScriptManager."""
        category = self.getCategory(categoryName, errExit=errExit)
        if not category: return None
        if scriptName not in category.scripts.keys():
            if errExit:
                raise Exception("Script %s under category %s doesn't exist in ScriptManager!" %(scriptName, categoryName))
            else:
                return None

        return category.scripts[scriptName]

    def listDependent(self, categoryName, scriptName, version=None, searchInOldVersions=False) :
        """list all scripts that are dependent on this script."""
        dScript = self.getScript(categoryName, scriptName)
        if version and version != dScript.version:
            dScript = self.getScript(categoryName, scriptName).oldVersions(version)
        
        dependent = []
        for category in self.categories.values():
            for script in category.scripts.values():
                if "%s-%s" %(dScript.category, dScript.name) in script.dependency \
                   and dScript.satisfyVersionReq(script.dependency["%s-%s" %(dScript.category, dScript.name)]):
                    dependent.append(script)

        if searchInOldVersions:
            for category in self.categories.values():
                for script in category.scripts.values():
                    for oldScript in script.oldVersions():
                        del oldScript.cfg["updateDescription"]
                        oldScript.cfg["main"]["updateDescription"]=""
                        oldScript.updateCfg()                        
                        if "%s-%s" %(dScript.category, dScript.name) in oldScript.dependency \
                          and dScript.satisfyVersionReq(oldScript.dependency["%s-%s" %(dScript.category, dScript.name)]):
                            dependent.append(oldScript)
        return dependent

    def removeAllVersions(self, categoryName, scriptName) :
        """Remove all versions of a script. """
        script = self.getScript(categoryName, scriptName)
        operator = users.validatePrivilege("remove all versions")

        dependent = self.listDependent(categoryName, scriptName)
        shutil.rmtree(os.path.join(LIB_DIR, categoryName, scriptName))
        shutil.rmtree(os.path.join(OLD_VER_DIR, categoryName, scriptName))
        del self.categories[categoryName].scripts[scriptName]
        del self.cfg[categoryName][scriptName]
        self.updateCfg()
        scriptLogger.info('%s remove all versions of script %s under category %s.' %(operator.name, scriptName, categoryName))

    def removeCategory(self, name) :
        """Remove a category."""
        operator = users.validatePrivilege("remove category")

        if len(self.categories[name].scripts ) > 0:
            scriptLogger.warning('Category %s is not empty, be careful to remove it!' %(name))

        if sys.version > '3':
            r =input("Do you still want to remove this category?(y to confirm, other to cancel)")
        else:
            r =raw_input("Do you still want to remove this category?(y to confirm, other to cancel)")

        if r !="y":
           sys.exit()
        shutil.rmtree(os.path.join(LIB_DIR, name))
        shutil.rmtree(os.path.join(OLD_VER_DIR, name))

        del self.categories[name]
        del self.cfg[name]
        self.updateCfg()

        scriptLogger.info('%s remove a category %s.' %(operator.name, name))

    def removeScript(self, categoryName, scriptName, version=None) :
        """Remove a script. Only the provider of the script has the privilege. 
           If the script has old version, old version will be pull back to lib directory."""
        script = self.getScript(categoryName, scriptName)
        operator = users.validatePrivilege("remove script", script.provider)
        
        shutil.rmtree(os.path.join(LIB_DIR, categoryName, scriptName))
        scriptLogger.info('%s remove a script %s version %s under category %s.' %(operator.name, scriptName, script.version, categoryName))
    
        oldVersions = script.oldVersions()
        if len(oldVersions) == 0:
            del self.categories[categoryName].scripts[scriptName]
            del self.cfg[categoryName][scriptName]
            self.updateCfg()
            scriptLogger.info('There is no old versions for script %s under category %s. The name of this script is released now.' %(scriptName, categoryName))
        else:
            latestVersion = oldVersions[-1]
            shutil.move(latestVersion.path , os.path.join(LIB_DIR, categoryName, scriptName))
            scriptLogger.info('Version %s of script %s under category %s is moved to lib directory.' %(latestVersion.version, scriptName, categoryName))

    def renameCategory(self, oldName, newName) :
        """Rename a category."""
        operator = users.validatePrivilege("rename category")
 
        category = self.getCategory(oldName) #validate if the category exists
        if self.getCategory(newName,errExit=False): raise Exception("Category %s already exists in ScriptManager!" %(newName))
        self.validateCSName(newName)

        shutil.move(os.path.join(LIB_DIR, oldName), os.path.join(LIB_DIR, newName))
        for script in category.scripts.values():
            script.category = newName
            script.updatePath()
            script.cfg['main']['category']=newName
            script.updateCfg()

        shutil.move(os.path.join(OLD_VER_DIR, oldName), os.path.join(OLD_VER_DIR, newName))
        for script in category.scripts.values():
            for oldScript in script.oldVersions():
                oldScript.category = newName
                oldScript.updatePath()
                oldScript.cfg['main']['category'] = newName
                oldScript.updateCfg()

        category.name = newName
        category.cfg["main"]["name"] = newName
        category.cfgPath=os.path.join(LIB_DIR, newName, CATEGORY_CFG)
        category.updateCfg()

        self.categories[newName] = self.categories.pop(oldName)
        self.cfg[newName]    = self.cfg.pop(oldName)
        self.updateCfg()
        scriptLogger.info('%s rename a category from %s to %s.' %(operator.name, oldName, newName))

    def renameScript(self, categoryName, oldName, newName) :
        """Rename a script."""
        operator = users.validatePrivilege("rename script")

        script = self.getScript(categoryName, oldName) #validate if the script exists
        if self.getScript(categoryName, newName, errExit=False):
            raise Exception("Script %s under category %s already exists in ScriptManager!" %(newName, categoryName))
        self.validateCSName(newName)

        for oldScript in script.oldVersions():
            oldScript.cfg['main']['name']= newName
            oldScript.updateCfg()
            oldScript.name = newName
            shutil.move(oldScript.mainScriptPath, os.path.join(OLD_VER_DIR, categoryName, oldName, oldScript.version, newName + SCRIPT_TYPE[script.scriptType]))
            oldScript.updatePath()
        if os.path.exists(os.path.join(OLD_VER_DIR, categoryName, oldName)):
            shutil.move(os.path.join(OLD_VER_DIR, categoryName, oldName), os.path.join(OLD_VER_DIR, categoryName, newName))

        script.cfg['main']['name'] = newName
        script.updateCfg()
        shutil.move(script.mainScriptPath, os.path.join(script.path, newName + SCRIPT_TYPE[script.scriptType]))
        shutil.move(os.path.join(LIB_DIR, categoryName, oldName), os.path.join(LIB_DIR, categoryName, newName))
        script.name = newName
        script.updatePath()

        self.categories[categoryName].scripts[newName] = self.categories[categoryName].scripts.pop(oldName)
        self.cfg[categoryName][newName]    = self.cfg[categoryName].pop(oldName)
        self.cfg[categoryName][newName]["mainScriptName"] = script.mainScriptName
        self.updateCfg()
        scriptLogger.info('%s rename a script under category %s from %s to %s.' %(operator.name, categoryName, oldName, newName))

    def updateCfg(self) :
        "update ScriptManager config."""
        writeJson(self.cfg, self.cfgPath)

    def validateCSName(self, name):
        """validate if the category/script name can be used in ScriptManager"""
        searchObj = re.search( r'[-]', name)
        if searchObj:
            raise Exception("Category/Script name should not contain '-'!")

scriptmanager = ScriptManager()
