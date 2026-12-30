from .utils import *
from .user import users
import getpass, logging #, pexpect, deepcopy

#userLogger is the child of ScriptManager logger
serverLogger = logging.getLogger("ScriptManager.server")

class Server(object) :
    """Class for user that use ScriptManager."""
    def __init__(self, cfg, name='') :
        self.cfg = cfg
        self.name = name
        #self.owner = cfg["owner"]
        #self.password = cfg["password"]
        self.active = cfg["active"]

    def __eq__(self, other) :
        return self.name == other.name

    def __str__(self) :
        return "Server: %s (active: %s)" % (self.name, self.active )

    '''def changeOwner(self, newOwner, newPassword, verbose=False):
        """change owner of all scripts in this server."""
        if self.owner == newOwner : raise Exception("The new owner is same as the old one!")
        oldOwner = self.owner
        oldPassword = self.password

        if self.active:
            # check newOwner's write priviledge of the parent directory of ScriptManager 
            if not isPathWritable(os.path.dirname(BASE_DIR), newOwner):
                raise Exception("%s doesn't have the 'w' priviledge of %s, please chmod!" %(newOwner, os.path.dirname(BASE_DIR)))

            # check oldOwner's write priviledge of the parent directory of ScriptManager 
            if not isPathWritable(os.path.dirname(BASE_DIR), oldOwner):
                raise Exception("%s doesn't have the 'w' priviledge of %s, please chmod!" %(oldOwner, os.path.dirname(BASE_DIR)))

            # check oldOwner's write priviledge of all directories in ScriptManager
            for root, dirs, files in os.walk(BASE_DIR):
                for dir in dirs:
                    if not isPathWritable(os.path.join(root, dir), oldOwner):
                        raise Exception("%s doesn't have the 'w' priviledge of %s." %(oldOwner, os.path.join(root, dir)))

            tmpdir = BASE_DIR+'_tmp'
            if os.path.exists(tmpdir):
                raise Exception("%s should be removed!" %(tmpdir))

            newProcess = self.switchUser(newOwner, newPassword, verbose)
            self.execCmd(newProcess, "cp -r %s %s" %(BASE_DIR, tmpdir), owner=newOwner, verbose=verbose)

            oldProcess = self.switchUser(verbose=verbose)
            self.execCmd(oldProcess, "rm -rf %s" %(tmpdir), verbose=verbose)

            self.execCmd(newProcess, "mv %s %s" %(tmpdir, BASE_DIR), owner=newOwner, verbose=verbose)

        self.owner = newOwner
        self.cfg["owner"] = newOwner

    def changePassword(self, newPassword):
        """change owner's password of this server."""
        self.password = newPassword
        self.cfg["password"] = newPassword'''

    def rename(self, newName) :
        """rename self."""
        self.name = newName

    '''def switchUser(self, owner='', password='', verbose=False):
        """open a child process and switch to the owner of the server."""
        owner = owner or self.owner
        password = password or self.password
        process = pexpect.spawn("su %s" %(owner))
        index = process.expect(["Password:", pexpect.EOF, pexpect.TIMEOUT])
        if index != 0: raise Exception("Couldn't execute `su %s`!" %(owner))
		    
        process.sendline(password)
        index = process.expect(["[\#\$]", pexpect.EOF, pexpect.TIMEOUT])
        if index != 0: raise Exception("%s couldn't login, please check username and password!" %(owner))
        if verbose: print("%s login success!" %(owner))

        return process

    def execCmd(self, process, cmd, expect="[\#\$]", owner='', verbose=False):
    	owner = owner or self.owner
        process.sendline(cmd)
        index = process.expect([expect, pexpect.EOF, pexpect.TIMEOUT])
        if index != 0: raise Exception("%s couldn't execute `%s`!" %(owner, cmd))
        if verbose: print("%s: %s" %(owner, cmd))'''

class Servers(object) :
    """Class for servers that ScriptManagers distribute."""
    def __init__(self) :
        self.cfgPath = os.path.join(CFG_DIR, 'servers.json')
        self.cfg = parseJson(self.cfgPath)
        self.servers={}

        for servername in self.cfg :
            self.servers[servername] = Server(self.cfg[servername], servername)
    
    #def addServer(self, servername, owner, password, active=0, notWithScript=False, notWithOldScripts=False) :
    def addServer(self, servername, active=0, notWithScript=False, notWithOldScripts=False) :
        """Add an server. Only admin can add server."""
        #judge if the operator has the privilege to add
        operator = users.validatePrivilege("add server")

        if servername in self.servers: raise Exception("%s is already a ScriptManager server!" %(servername))

        if active: 
	        for server in self.servers:
	        	if self.servers[server]["active"]: self.servers[server]["active"] = 0

        if not notWithScript or not notWithOldScripts:
            from .script import scriptmanager
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    if not notWithScript:
                        pathInEnv = {}
                        otherServers = script.cfg["main"]["pathInEnv"].keys()
                        if len(otherServers):
                             for key in script.cfg["main"]["pathInEnv"][otherServers[0]].keys():
                                pathInEnv[key] =  ""
                        script.cfg["main"]["pathInEnv"][servername] = pathInEnv
                        script.updateCfg()
                    if not notWithOldScripts:
                        for oldScript in script.oldVersions():
                            pathInEnv = {}
                            otherServers = oldScript.cfg["main"]["pathInEnv"].keys()
                            if len(otherServers):
                                for key in oldScript.cfg["main"]["pathInEnv"][otherServers[0]].keys():
    	                            pathInEnv[key] =  ""
                            oldScript.cfg["main"]["pathInEnv"][servername] = pathInEnv
                            oldScript.updateCfg()
        if not notWithScript:
            serverLogger.info('server name %s are added in all scripts, too.' %(servername))
        if not notWithOldScripts:
            serverLogger.info('server name %s are added in all old version scripts, too.' %(servername))

        #add server
        #newServer = Server({"owner": owner, "password": password, "active": active}, servername)
        newServer = Server({"active": active}, servername)
        self.servers[servername] = newServer
        self.cfg[servername] = newServer.cfg
        self.updateCfg()

        serverLogger.info('%s add a new server %s.' %(operator.name, newServer.name))

    '''def changeOwner(self, servername, newOwner, newPassword):
        """change owner of all scripts in this server."""
        operator = self.validatePrivilege("change serverOwner")
        self.servers[servername].changeOwner(newOwner, newPassword)
        self.updateCfg()

    def changePassword(self, servername, newPassword):
        """change owner's password of this server."""
        operator = self.validatePrivilege("change serverPassword")
        self.servers[servername].changePassword(newPassword)
        self.updateCfg()'''

    def getCurServer(self):    
        """get current server of this ScriptManager."""
        for server in self.servers:
        	if self.servers[server].active: return server

    def renameServer(self, oldName, newName, notWithScript=False, notWithOldScripts=False) :
        """rename a server."""
        operator = users.validatePrivilege("rename server")
        if newName in self.servers: raise Exception("%s already exists in ScriptManager!" %(newName))
        if oldName not in self.servers: raise Exception("%s doesn't exist in ScriptManager!" %(oldName))

        if not notWithScript or not notWithOldScripts:
            from .script import scriptmanager
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    if not notWithScript:
                        script.cfg["main"]["pathInEnv"][newName] = script.cfg["main"]["pathInEnv"].pop(oldName)
                        script.updateCfg()
                    if not notWithOldScripts:
                        for oldScript in script.oldVersions():
                            oldScript.cfg["main"]["pathInEnv"][newName] = oldScript.cfg["main"]["pathInEnv"].pop(oldName)
                            oldScript.updateCfg()
        if not notWithScript:
            serverLogger.info('server name %s in all scripts are renamed to %s, too.' %(oldName, newName))
        if not notWithOldScripts:
            serverLogger.info('server name %s in all old version scripts are renamed to %s, too.' %(oldName, newName))

        self.servers[newName] = self.servers.pop(oldName)
        self.cfg[newName] = self.cfg.pop(oldName)
        self.servers[newName].rename(newName)
        self.updateCfg()
        serverLogger.info('%s rename server %s to %s.' %(operator.name, oldName, newName))

    def removeServer(self, servername, notWithScript=False, notWithOldScripts=False) :
        """remove a server."""
        operator = users.validatePrivilege("remove server")
        if servername not in self.servers: raise Exception("%s doesn't exist in ScriptManager!" %(servername))

        if not notWithScript or not notWithOldScripts:
            from .script import scriptmanager
            for category in scriptmanager.categories.values():
                for script in category.scripts.values():
                    if not notWithScript:
                        del script.cfg["main"]["pathInEnv"][servername]
                        script.updateCfg()
                    if not notWithOldScripts:
                        for oldScript in script.oldVersions():
                            del oldScript.cfg["main"]["pathInEnv"][servername]
                            oldScript.updateCfg()
        if not notWithScript:
            serverLogger.info('server name %s in all scripts are removed, too.' %(servername))
        if not notWithOldScripts:
            serverLogger.info('server name %s in all old version scripts are removed, too.' %(servername))

        del self.servers[servername]
        del self.cfg[servername]
        self.updateCfg()
        serverLogger.info('%s removes server %s.' %(operator.name, servername))

    def setCurServer(self, servername):    
        """set current server of this ScriptManager."""
        operator = users.validatePrivilege("set curServer")

        oldServer = ''
        for server in self.servers:
        	if self.servers[server].active: oldServer = server
        	self.servers[server].active = 1 if servername == server else 0
        	self.cfg[server]["active"] = 1 if servername == server else 0

        self.updateCfg()
        serverLogger.info('%s set %s as current server instead of %s.' %(operator.name, servername, oldServer))

    def updateCfg(self) :
        """Update users config."""
        writeJson(self.cfg, self.cfgPath)

servers = Servers()
CUR_SERVER = servers.getCurServer()
ALL_SERVER = servers.servers.keys()
